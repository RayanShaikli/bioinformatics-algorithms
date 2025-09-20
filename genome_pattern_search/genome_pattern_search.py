#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Genome String Matching — Narrative, Comparative Report
------------------------------------------------------
Demonstrates three classic string-search strategies on a genomic FASTA:

  • Naive exact matching  (counts alignments and character comparisons)
  • Boyer–Moore exact     (bad-character + good-suffix heuristics)
  • Approximate matching  (pigeonhole + k-mer index + Hamming ≤ e)

The script prints a well-formatted, story-like report:
  - Data overview
  - Method sections with results and timings
  - A comparative analysis that calls out which was faster/better here
  - Practical guidance on when each method shines

Usage example:
  python genome_string_matching.py \
      --fasta chr1.GRCh38.excerpt.fasta \
      --pattern GGCGCGGTGGCTCACGCCTGTAATCCCAGCACTTTGGGAGGCCGAGG \
      --pattern_approx GGCGCGGTGGCTCACGCCTGTAAT \
      --errors 2 \
      --segment 8
"""

from __future__ import annotations
from typing import List, Tuple, Dict
from collections import defaultdict, Counter
import bisect
import argparse
import time
import os

# ------------------------------------------------------------
# I/O
# ------------------------------------------------------------

def read_fasta_text(path: str) -> str:
    """Read a FASTA into one uppercase string, ignoring header lines."""
    seq_parts: List[str] = []
    with open(path, "r") as f:
        for line in f:
            if not line:
                continue
            if line.startswith(">"):
                continue
            seq_parts.append(line.strip())
    return "".join(seq_parts).upper()

# ------------------------------------------------------------
# Pretty printing
# ------------------------------------------------------------

def print_header(title: str):
    bar = "=" * 70
    print("\n" + bar)
    print(title.upper())
    print(bar)

def print_subheader(title: str):
    print("\n" + title)
    print("-" * len(title))

def print_table(headers: List[str], rows: List[List[str]]):
    widths = [len(h) for h in headers]
    for row in rows:
        for i, cell in enumerate(row):
            widths[i] = max(widths[i], len(str(cell)))
    fmt = "  ".join("{:<" + str(w) + "}" for w in widths)
    print(fmt.format(*headers))
    print(fmt.format(*["-" * w for w in widths]))
    for row in rows:
        print(fmt.format(*row))

def human_time(seconds: float) -> str:
    if seconds < 1e-3:
        return f"{seconds*1e6:.1f} µs"
    if seconds < 1:
        return f"{seconds*1e3:.1f} ms"
    return f"{seconds:.3f} s"

# ------------------------------------------------------------
# Naive exact matching
# ------------------------------------------------------------

def naive(p: str, t: str) -> Tuple[List[int], int, int]:
    """Return (occurrences, #alignments, #character_comparisons)."""
    m, n = len(p), len(t)
    occ: List[int] = []
    alignments = 0
    comparisons = 0
    for i in range(n - m + 1):
        alignments += 1
        j = 0
        while j < m:
            comparisons += 1
            if t[i + j] != p[j]:
                break
            j += 1
        if j == m:
            occ.append(i)
    return occ, alignments, comparisons

# ------------------------------------------------------------
# Boyer–Moore exact matching (self-contained)
# ------------------------------------------------------------

class BoyerMoore:
    """Boyer–Moore preprocessor with bad-character and good-suffix tables."""
    def __init__(self, pat: str, alphabet: str = "ACGTN"):
        self.p = pat
        self.m = len(pat)
        self.alphabet = alphabet
        self._build_bad_character()
        self._build_good_suffix()

    def _build_bad_character(self):
        m = self.m
        self.last: Dict[str, List[int]] = {c: [-1]*m for c in self.alphabet}
        last_pos = {c: -1 for c in self.alphabet}
        for i, ch in enumerate(self.p):
            last_pos[ch] = i
            for c in self.alphabet:
                self.last[c][i] = last_pos[c]

    def bad_character_rule(self, i: int, c: str) -> int:
        lo = self.last.get(c, [-1]*self.m)[i] if i < self.m else -1
        return max(1, i - lo)

    def _build_good_suffix(self):
        p = self.p
        m = self.m

        def z_array(s: str) -> List[int]:
            Z = [0]*len(s)
            Z[0] = len(s)
            l = r = 0
            for i in range(1, len(s)):
                if i <= r:
                    Z[i] = min(r - i + 1, Z[i - l])
                while i + Z[i] < len(s) and s[Z[i]] == s[i + Z[i]]:
                    Z[i] += 1
                if i + Z[i] - 1 > r:
                    l, r = i, i + Z[i] - 1
            return Z

        N = z_array(p[::-1])[::-1]  # matches of suffixes against prefixes

        self.Lprime = [0]*m
        for j in range(m-1):
            i = m - N[j]
            if i < m:
                self.Lprime[i] = j+1

        self.lprime = [0]*m
        longest = 0
        for j in range(m-1, -1, -1):
            if N[j] == j+1:
                longest = max(longest, N[j])
            self.lprime[j] = longest

    def good_suffix_rule(self, i: int) -> int:
        m = self.m
        if i == m - 1:
            return 1
        j = i + 1
        if self.Lprime[j] > 0:
            return m - self.Lprime[j]
        return m - self.lprime[j]

    def match_skip(self) -> int:
        m = self.m
        return m - self.lprime[1] if m > 1 else 1

def boyer_moore_search(p: str, t: str, alphabet: str = "ACGTN") -> Tuple[List[int], int]:
    """Return (occurrences, checks) where 'checks' counts the alignments inspected."""
    bm = BoyerMoore(p, alphabet)
    m, n = len(p), len(t)
    occ: List[int] = []
    i = 0
    checks = 0
    while i <= n - m:
        checks += 1
        shift = 1
        mismatched = False
        for j in range(m-1, -1, -1):
            if p[j] != t[i + j]:
                bc = bm.bad_character_rule(j, t[i + j])
                gs = bm.good_suffix_rule(j)
                shift = max(shift, bc, gs)
                mismatched = True
                break
        if not mismatched:
            occ.append(i)
            shift = max(shift, bm.match_skip())
        i += shift
    return occ, checks

# ------------------------------------------------------------
# Approximate matching (pigeonhole + k-mer index + Hamming ≤ e)
# ------------------------------------------------------------

class KmerIndex:
    """Alphabetized index of all k-mers in text; supports prefix query."""
    def __init__(self, t: str, k: int):
        self.k = k
        self.index: List[Tuple[str, int]] = []
        for i in range(0, len(t) - k + 1):
            self.index.append((t[i:i+k], i))
        self.index.sort()

    def query(self, kmer: str) -> Tuple[List[int], int]:
        i = bisect.bisect_left(self.index, (kmer, -1))
        hits: List[int] = []
        comps = 0
        while i < len(self.index) and self.index[i][0] == kmer:
            hits.append(self.index[i][1])
            i += 1
            comps += 1
        return hits, comps

def pigeonhole_segments(p: str, errors: int) -> List[Tuple[str, int]]:
    """Split p into errors+1 segments; return [(segment, offset_in_p)]."""
    blocks = errors + 1
    L = len(p)
    q, r = divmod(L, blocks)  # r blocks of length q+1, others q
    segs: List[Tuple[str, int]] = []
    start = 0
    for b in range(blocks):
        step = q + 1 if b < r else q
        segs.append((p[start:start+step], start))
        start += step
    return segs

def hamming(a: str, b: str) -> int:
    if len(a) != len(b):
        raise ValueError("Hamming distance requires equal lengths")
    return sum(x != y for x, y in zip(a, b))

def approx_search_pigeonhole(
    p: str, t: str, segment_len: int, errors: int
) -> Tuple[List[int], int, int]:
    """
    Return (confirmed_positions, total_index_hits, unique_candidates_evaluated) using:
      - K-mer index on text (k = segment_len)
      - Pigeonhole segmentation of pattern into errors+1 blocks
      - Verify candidate windows with Hamming ≤ errors
    """
    if segment_len <= 0:
        raise ValueError("segment_len must be > 0")
    if errors < 0:
        raise ValueError("errors must be >= 0")

    idx = KmerIndex(t, segment_len)
    segs = pigeonhole_segments(p, errors)
    tl, pl = len(t), len(p)

    candidates: set[int] = set()
    total_hits = 0

    for seg, offset in segs:
        if len(seg) < segment_len:
            # Too short to query the index; skip this block
            continue
        hits, comps = idx.query(seg[:segment_len])
        total_hits += comps
        for h in hits:
            start = h - offset
            if 0 <= start <= tl - pl:
                candidates.add(start)

    confirmed: List[int] = []
    for s in sorted(candidates):
        window = t[s:s+pl]
        if len(window) == pl and hamming(p, window) <= errors:
            confirmed.append(s)

    return confirmed, total_hits, len(candidates)

# ------------------------------------------------------------
# Report
# ------------------------------------------------------------

def run_report(
    fasta_path: str,
    pattern_exact: str,
    pattern_approx: str,
    errors: int = 2,
    segment_len: int = 8,
    alphabet: str = "ACGTN",
):
    if not os.path.exists(fasta_path):
        raise SystemExit(f"Missing {fasta_path}. Place it alongside this script and rerun.")

    # Load text
    t0 = time.perf_counter()
    text = read_fasta_text(fasta_path)
    t1 = time.perf_counter()

    # ---------------- Data overview ----------------
    print("\nData Overview")
    print("-------------")
    n = len(text)
    base_counts = Counter(text)
    gc = 100.0 * (base_counts.get("G", 0) + base_counts.get("C", 0)) / n if n else 0.0
    print(f"File:   {os.path.basename(fasta_path)}")
    print(f"Length: {n:,} bp")
    print(f"GC%:    {gc:.2f}\n")

    # ---------------- Naive exact ------------------
    ne0 = time.perf_counter()
    occ_naive, aligns_naive, comps_naive = naive(pattern_exact, text)
    ne1 = time.perf_counter()

    print("Exact Matching (Naive)")
    print("----------------------")
    print(f"Pattern: {pattern_exact}")
    print(f"Matches: {len(occ_naive)}")
    print(f"Alignments: {aligns_naive:,}")
    print(f"Comparisons: {comps_naive:,}")
    print(f"Time: {human_time(ne1 - ne0)}\n")

    # ---------------- Boyer–Moore ------------------
    bm0 = time.perf_counter()
    occ_bm, checks_bm = boyer_moore_search(pattern_exact, text, alphabet)
    bm1 = time.perf_counter()

    print("Exact Matching (Boyer–Moore)")
    print("----------------------------")
    print(f"Pattern: {pattern_exact}")
    print(f"Matches: {len(occ_bm)}")
    print(f"Alignments checked: {checks_bm:,}")
    print(f"Time: {human_time(bm1 - bm0)}\n")

    # --------- Approximate (pigeonhole + index) ----
    ap0 = time.perf_counter()
    occ_apx, hits_apx, cand_apx = approx_search_pigeonhole(
        pattern_approx, text, segment_len, errors
    )
    ap1 = time.perf_counter()

    print("Approximate Matching (Pigeonhole + Index + Hamming)")
    print("---------------------------------------------------")
    print(f"Pattern: {pattern_approx}")
    print(f"Errors ≤ {errors}")
    print(f"Segment k: {segment_len}")
    print(f"Confirmed matches: {len(occ_apx)}")
    print(f"Candidates evaluated: {cand_apx}")
    print(f"Index hits: {hits_apx}")
    print(f"Time: {human_time(ap1 - ap0)}\n")

    # ---------------- Comparative summary -------------
    print("Comparative Summary")
    print("-------------------")
    headers = ["Method", "Matches", "Alignments", "Comparisons", "Index Hits", "Time"]
    rows = [
        ["Naive", len(occ_naive), f"{aligns_naive:,}", f"{comps_naive:,}", "-", human_time(ne1 - ne0)],
        ["Boyer–Moore", len(occ_bm), f"{checks_bm:,}", "-", "-", human_time(bm1 - bm0)],
        ["Approximate", len(occ_apx), "-", "-", str(hits_apx), human_time(ap1 - ap0)],
    ]
    print_table(headers, rows)

    # ---------------- Derived metrics -----------------
    print("Derived Metrics")
    print("---------------")
    speedup_time = (ne1 - ne0) / (bm1 - bm0) if (bm1 - bm0) > 0 else float("inf")
    align_reduction = (1.0 - (checks_bm / aligns_naive)) * 100.0 if aligns_naive else 0.0
    precision = (len(occ_apx) / cand_apx) * 100.0 if cand_apx else 0.0

    rows2 = [
        ["Speedup (Naive → BM)", f"{speedup_time:.2f}×"],
        ["Alignments reduced", f"{align_reduction:.1f}%"],
        ["Approximate precision", f"{precision:.1f}%"],
    ]
    print_table(["Metric", "Value"], rows2)

    # ---------------- Timings (end-to-end) ----------
    t2 = time.perf_counter()
    print("Timings (End-to-End)")
    print("--------------------")
    rows3 = [
        ["Load FASTA", human_time(t1 - t0)],
        ["Naive exact", human_time(ne1 - ne0)],
        ["Boyer–Moore exact", human_time(bm1 - bm0)],
        ["Approximate matching", human_time(ap1 - ap0)],
        ["Total", human_time(t2 - t0)],
    ]
    print_table(["Phase", "Time"], rows3)


# ------------------------------------------------------------
# CLI
# ------------------------------------------------------------

def cli():
    ap = argparse.ArgumentParser(
        description="Genome String Matching — Naive, Boyer–Moore, and Approximate (pigeonhole + index)",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    ap.add_argument("--fasta", type=str, default="reads.fasta", help="Genome FASTA path (text)")
    ap.add_argument("--pattern", type=str,
                    default="GGCGCGGTGGCTCACGCCTGTAATCCCAGCACTTTGGGAGGCCGAGG",
                    help="Pattern for exact matching")
    ap.add_argument("--pattern_approx", type=str,
                    default="GGCGCGGTGGCTCACGCCTGTAAT",
                    help="Pattern for approximate matching")
    ap.add_argument("--errors", type=int, default=2, help="Allowed Hamming errors (approximate)")
    ap.add_argument("--segment", type=int, default=8, help="Index k-mer length for approximate matching")
    ap.add_argument("--alphabet", type=str, default="ACGTN", help="Alphabet for Boyer–Moore")
    args = ap.parse_args()

    run_report(
        fasta_path=args.fasta,
        pattern_exact=args.pattern,
        pattern_approx=args.pattern_approx,
        errors=args.errors,
        segment_len=args.segment,
        alphabet=args.alphabet,
    )

if __name__ == "__main__":
    cli()
