#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Genome Analysis Toolkit — Compact Report
----------------------------------------
Loads:
  • Genome excerpt (FASTA)
  • Sequencing reads (FASTQ; sequences only)

Reports (concise):
  1) Data overview (genome length/GC%, reads count/lengths/uniqueness, rough coverage)
  2) Approximate pattern matching (edit distance) for two patterns + a few best match positions
  3) Overlap graph summary (exact suffix/prefix ≥ k): edges and nodes with ≥1 out-edge
  4) Top k-mers in reads
  5) Timings

Example:
  python genome_analysis.py --fasta chr1.1.GRCh38.excerpt.fasta \
     --fastq ERR266411_1.for_asm.fastq --pattern1 GCTGATCGATCGTACG \
     --pattern2 GATTTACCAGATTGAG --k 30 --kmer 6
"""

from typing import List, Dict, Set, Tuple
from collections import defaultdict, Counter
import time
import os

# -------------------- I/O --------------------

def read_fasta_genome(path: str) -> str:
    seq_parts = []
    with open(path, 'r') as f:
        for line in f:
            if not line:
                continue
            if line.startswith('>'):
                continue
            seq_parts.append(line.strip())
    return ''.join(seq_parts).upper()

def read_fastq_reads(path: str) -> List[str]:
    reads = []
    with open(path, 'r') as f:
        while True:
            header = f.readline()
            if not header:
                break
            seq = f.readline().strip()
            _ = f.readline()   # '+'
            _ = f.readline()   # quality
            if not seq:
                break
            reads.append(seq.upper())
    return reads

# -------------------- Small utilities --------------------

def base_counts(seq: str) -> Dict[str, int]:
    c = Counter(seq)
    return {nt: c.get(nt, 0) for nt in "ACGTN"}

def gc_pct(seq: str) -> float:
    if not seq:
        return 0.0
    c = Counter(seq)
    return 100.0 * (c.get("G", 0) + c.get("C", 0)) / len(seq)

def summarize_lengths(reads: List[str]) -> Tuple[int, float, int]:
    """Return (min_len, mean_len, max_len)."""
    if not reads:
        return (0, 0.0, 0)
    lens = [len(r) for r in reads]
    return (min(lens), sum(lens)/len(lens), max(lens))

def kmer_frequencies_from_reads(reads: List[str], k: int, top: int = 10) -> List[Tuple[str, int]]:
    if not reads or k <= 0:
        return []
    counter = Counter()
    for r in reads:
        if len(r) >= k:
            for i in range(len(r) - k + 1):
                mer = r[i:i+k]
                if "N" in mer:
                    continue
                counter[mer] += 1
    return counter.most_common(top)

def print_table(headers: List[str], rows: List[List[str]]):
    widths = [len(h) for h in headers]
    for row in rows:
        for i, cell in enumerate(row):
            widths[i] = max(widths[i], len(str(cell)))
    fmt = "  ".join("{:<" + str(w) + "}" for w in widths)
    print(fmt.format(*headers))
    print(fmt.format(*["-"*w for w in widths]))
    for row in rows:
        print(fmt.format(*row))
    print()

# -------------------- Edit distance (approx match) --------------------

def approx_edit_distance_with_positions(pattern: str, text: str) -> Tuple[int, List[int]]:
    """
    Minimal edit distance of pattern anywhere in text, plus all end positions (j) achieving that minimum.
    Returns (min_dist, end_positions). Start = j - len(pattern).
    """
    m, n = len(pattern), len(text)
    D = [[0]*(n+1) for _ in range(m+1)]
    for i in range(m+1):
        D[i][0] = i
    for j in range(n+1):
        D[0][j] = 0
    for i in range(1, m+1):
        pi = pattern[i-1]
        Di = D[i]
        Dim1 = D[i-1]
        for j in range(1, n+1):
            distHor = Di[j-1] + 1
            distVer = Dim1[j] + 1
            distDiag = Dim1[j-1] + (0 if pi == text[j-1] else 1)
            Di[j] = min(distHor, distVer, distDiag)
    row = D[m]
    min_dist = min(row)
    ends = [j for j, v in enumerate(row) if v == min_dist]
    return min_dist, ends

# -------------------- Overlap graph (exact suffix/prefix) --------------------

def overlap(a: str, b: str, min_length: int = 3) -> int:
    """Length of the longest suffix of a matching a prefix of b, at least min_length; else 0."""
    start = 0
    while True:
        start = a.find(b[:min_length], start)
        if start == -1:
            return 0
        if b.startswith(a[start:]):
            return len(a) - start
        start += 1

def overlap_graph_summary(reads: List[str], k: int) -> Tuple[int, int]:
    """
    Return (edges, nodes_with_outdeg>=1) for exact suffix/prefix overlaps of length >= k.
    Ignores self-overlaps and reverse complements.
    """
    n = len(reads)
    if n == 0:
        return (0, 0)

    pref_map: Dict[str, List[int]] = defaultdict(list)
    for j, b in enumerate(reads):
        if len(b) >= k:
            pref_map[b[:k]].append(j)

    edges = 0
    out_nodes: set[int] = set()

    for i, a in enumerate(reads):
        if len(a) < k:
            continue
        suf = a[-k:]
        for j in pref_map.get(suf, ()):
            if j == i:
                continue
            b = reads[j]
            if overlap(a, b, min_length=k) > 0:
                edges += 1
                out_nodes.add(i)

    return edges, len(out_nodes)

# -------------------- Main analysis (concise) --------------------

def run_analysis(
    fasta_path: str,
    fastq_path: str,
    pattern1: str,
    pattern2: str,
    k_overlap: int = 30,
    kmer_k: int = 6
):
    t0 = time.perf_counter()
    if not os.path.exists(fasta_path):
        raise SystemExit(f"Missing {fasta_path}. Place it in the same folder and rerun.")
    if not os.path.exists(fastq_path):
        raise SystemExit(f"Missing {fastq_path}. Place it in the same folder and rerun.")

    genome = read_fasta_genome(fasta_path)
    reads  = read_fastq_reads(fastq_path)
    t1 = time.perf_counter()

    # 1) Data overview
    print("\n==============================")
    print("DATA OVERVIEW")
    print("==============================")
    g_len = len(genome)
    g_gc  = gc_pct(genome)
    r_cnt = len(reads)
    r_min, r_mean, r_max = summarize_lengths(reads)
    r_unique = len(set(reads))
    cov = (r_cnt * r_mean / g_len) if g_len and r_mean else 0.0

    rows = [
        ["Genome length (bp)", f"{g_len}"],
        ["Genome GC%        ", f"{g_gc:.2f}"],
        ["Reads (total)     ", f"{r_cnt}"],
        ["Reads (unique)    ", f"{r_unique}"],
        ["Read length (min/mean/max)", f"{r_min} / {r_mean:.1f} / {r_max}"],
        ["Rough coverage (×)", f"{cov:.2f}"],
    ]
    print_table(["Metric", "Value"], rows)

    # 2) Approximate matching (two patterns)
    print("APPROXIMATE PATTERN MATCHING (EDIT DISTANCE)")
    print("--------------------------------------------")
    for tag, patt in [("Pattern 1", pattern1), ("Pattern 2", pattern2)]:
        mdist, ends = approx_edit_distance_with_positions(patt, genome)
        p = len(patt)
        starts = [j - p for j in ends]
        show = min(5, len(ends))
        pos_rows = [[str(starts[i]), str(ends[i])] for i in range(show)]
        print(f"- {tag}: {patt}")
        print(f"  Minimal edit distance: {mdist}")
        if pos_rows:
            print_table(["Start", "End"], pos_rows)
        else:
            print("  (no positions)")
    # 3) Overlap graph summary
    print("OVERLAP GRAPH (exact suffix/prefix ≥ k)")
    print("---------------------------------------")
    edges, out_nodes = overlap_graph_summary(reads, k_overlap)
    print_table(["k", "Edges", "Nodes with out-degree≥1"], [[str(k_overlap), str(edges), str(out_nodes)]])

    # 4) Top k-mers in reads
    print("TOP K-MERS IN READS")
    print("-------------------")
    top_k = kmer_frequencies_from_reads(reads, kmer_k, top=10)
    if top_k:
        print_table(["k-mer", "Count"], [[mer, str(cnt)] for mer, cnt in top_k])
    else:
        print("(no k-mers found)\n")

    # 5) Timings
    t2 = time.perf_counter()
    print("TIMINGS")
    print("-------")
    print_table(
        ["Phase", "Seconds"],
        [
            ["Load (FASTA+FASTQ)", f"{t1 - t0:.3f}"],
            ["Analysis",            f"{t2 - t1:.3f}"],
            ["Total",               f"{t2 - t0:.3f}"],
        ],
    )

# -------------------- CLI --------------------

def cli():
    import argparse
    p = argparse.ArgumentParser(description="Genome Analysis Toolkit — compact report")
    p.add_argument("--fasta", type=str, default="reads.fasta", help="Genome FASTA path")
    p.add_argument("--fastq", type=str, default="reads.fastq", help="Reads FASTQ path")
    p.add_argument("--pattern1", type=str, default="GCTGATCGATCGTACG", help="Pattern 1 for approximate matching")
    p.add_argument("--pattern2", type=str, default="GATTTACCAGATTGAG", help="Pattern 2 for approximate matching")
    p.add_argument("--k", type=int, default=30, help="Overlap graph k (suffix/prefix length)")
    p.add_argument("--kmer", type=int, default=6, help="k for top k-mers in reads")
    args = p.parse_args()
    run_analysis(args.fasta, args.fastq, args.pattern1, args.pattern2, k_overlap=args.k, kmer_k=args.kmer)

if __name__ == "__main__":
    cli()
