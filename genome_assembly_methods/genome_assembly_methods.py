"""
Sequence Assembly Toolkit — Greedy, de Bruijn, and Exact SCS (with time estimates)
-----------------------------------------------------------------------------------
Single-file script that:
  • Describes the reads (counts, lengths, uniqueness)
  • Runs and times:
      - Greedy overlap assembly (with overlap stats)
      - de Bruijn (Eulerian) assembly
      - Exact SCS (bitmask DP) if feasible; otherwise prints an estimated runtime
        based on problem size limits. Also prints a brute-force (n!) estimate.
  • Prints:
      - Overall information about the data
      - One subsection per assembly approach
      - Base composition and Top k-mers (from the longest assembled contig)
      - Results summary table and a recommendation

Usage:
  python assembly.py report --fastq reads.fq --k 30 --kdb 31 --expected 15894 --kmer 6 --exact_cap 22
"""

from __future__ import annotations
import itertools
import time
import math
from collections import defaultdict, Counter
from typing import Dict, Iterable, List, Tuple, Set, Optional

# ----------------------------
# Overlap & SCS helpers
# ----------------------------

def overlap(a: str, b: str, min_length: int = 1) -> int:
    """Length of the longest suffix of a that matches a prefix of b (>= min_length)."""
    start = 0
    while True:
        start = a.find(b[:min_length], start)
        if start == -1:
            return 0
        if b.startswith(a[start:]):
            return len(a) - start
        start += 1

def read_fastq(path: str) -> List[str]:
    seqs: List[str] = []
    with open(path, "r") as fh:
        while True:
            name = fh.readline()
            if not name:
                break
            seq = fh.readline().strip()
            fh.readline()  # '+'
            fh.readline()  # qual
            if not seq:
                break
            seqs.append(seq)
    return seqs

# ----------------------------
# Greedy overlap assembler
# ----------------------------

def _pick_maximal_overlap(reads: List[str], k: int):
    pref: Dict[str, Set[str]] = defaultdict(set)
    for r in reads:
        pref[r[:k]].add(r)
    best_olen = 0
    best_a = best_b = None
    for a in reads:
        suf = a[-k:]
        for b in pref.get(suf, ()):
            if a == b:
                continue
            olen = overlap(a, b, min_length=k)
            if olen > best_olen:
                best_a, best_b, best_olen = a, b, olen
    return best_a, best_b, best_olen

def assemble_greedy_with_stats(reads: Iterable[str], k_start: int = 30):
    work = list(set(reads))
    overlaps_used: List[int] = []
    k_relaxations = 0
    k = max(1, k_start)

    while len(work) > 1:
        a, b, olen = _pick_maximal_overlap(work, k)
        if olen == 0:
            k = max(1, k - 1)
            k_relaxations += 1
            a, b, olen = _pick_maximal_overlap(work, k)
            if olen == 0:
                b = work.pop()
                a = work.pop()
                work.append(a + b)
                overlaps_used.append(0)
                continue
        work.remove(a)
        work.remove(b)
        work.append(a + b[olen:])
        overlaps_used.append(olen)

    contig = work[0]
    stats = {
        "merges": len(overlaps_used),
        "overlaps_used": overlaps_used,
        "k_relaxations": k_relaxations,
        "k_start": k_start,
        "k_final": k,
    }
    return contig, stats

# ----------------------------
# de Bruijn (Eulerian) assembler
# ----------------------------

def build_debruijn(reads: Iterable[str], k: int):
    adj: Dict[str, List[str]] = defaultdict(list)
    indeg: Dict[str, int] = defaultdict(int)
    outdeg: Dict[str, int] = defaultdict(int)
    for r in reads:
        if len(r) < k:
            continue
        for i in range(len(r) - k + 1):
            kmer = r[i:i+k]
            u = kmer[:-1]
            v = kmer[1:]
            adj[u].append(v)
            outdeg[u] += 1
            indeg[v] += 1
    return adj, indeg, outdeg

def _choose_start(adj, indeg, outdeg) -> Optional[str]:
    nodes = set(list(adj.keys()) + list(indeg.keys()) + list(outdeg.keys()))
    for v in nodes:
        if outdeg[v] == indeg[v] + 1:
            return v
    for v in nodes:
        if outdeg[v] > 0:
            return v
    return None

def eulerian_path(adj, indeg, outdeg) -> List[str]:
    start = _choose_start(adj, indeg, outdeg)
    if start is None:
        return []
    iters = {u: iter(adj[u]) for u in adj}
    path: List[str] = []
    stack: List[str] = [start]
    for v in set(list(indeg.keys()) + list(outdeg.keys())):
        if v not in iters:
            iters[v] = iter(())
    while stack:
        v = stack[-1]
        try:
            w = next(iters[v])
            stack.append(w)
        except StopIteration:
            path.append(stack.pop())
    path.reverse()
    return path

def assemble_debruijn(reads: Iterable[str], k: int) -> str:
    adj, indeg, outdeg = build_debruijn(reads, k)
    path = eulerian_path(adj, indeg, outdeg)
    if not path:
        return ""
    seq = path[0]
    for node in path[1:]:
        seq += node[-1]
    return seq

# ----------------------------
# Exact SCS (bitmask DP) when feasible
# ----------------------------

def remove_contained(strings: List[str]) -> List[str]:
    """Remove any string that is a substring of another (dedup preserves order)."""
    uniq = list(dict.fromkeys(strings))
    keep = []
    for i, s in enumerate(uniq):
        contained = False
        for j, t in enumerate(uniq):
            if i != j and s in t:
                contained = True
                break
        if not contained:
            keep.append(s)
    return keep

def exact_scs_dp(strings: List[str]) -> str:
    """Exact SCS via bitmask DP (O(n^2·2^n)). Returns optimal superstring."""
    n = len(strings)
    ov = [[0]*n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i != j:
                ov[i][j] = overlap(strings[i], strings[j], 1)
    dp: Dict[int, List[Optional[str]]] = {1<<i: [None]*n for i in range(n)}
    for i in range(n):
        dp[1<<i][i] = strings[i]
    for mask in range(1, 1<<n):
        if mask not in dp:
            continue
        row = dp[mask]
        for j, sj in enumerate(row):
            if sj is None:
                continue
            for k in range(n):
                if mask & (1<<k):
                    continue
                new_mask = mask | (1<<k)
                cand = sj + strings[k][ov[j][k]:]
                bucket = dp.get(new_mask)
                if bucket is None:
                    bucket = [None]*n
                    dp[new_mask] = bucket
                if bucket[k] is None or len(cand) < len(bucket[k]):
                    bucket[k] = cand
    full = (1<<n) - 1
    best = None
    if full in dp:
        for s in dp[full]:
            if s is not None and (best is None or len(s) < len(best)):
                best = s
    return best or ""

# ----------------------------
# SAFE TIME ESTIMATORS (log-space, output in years)
# ----------------------------

def _humanize_from_log_years(log_s: float) -> str:
    """
    Convert ln(seconds) -> human-readable *years*.
    For astronomically large values, return ~10^X years.
    """
    SECS_PER_YEAR = 31536000.0  # 365 days
    LN_Y = math.log(SECS_PER_YEAR)

    try:
        # ln(years) = ln(seconds) - ln(secs/year)
        log_y = log_s - LN_Y

        if log_y < math.log(1e-3):
            return f"{math.exp(log_y - math.log(1e-3)):.1f} milli-years"
        if log_y < 0:
            return f"{math.exp(log_y):.3f} years"
        if log_y < math.log(1e3):
            return f"{math.exp(log_y):.1f} years"
        if log_y < math.log(1e6):
            return f"{math.exp(log_y - math.log(1e3)):.1f} thousand years"
        if log_y < math.log(1e9):
            return f"{math.exp(log_y - math.log(1e6)):.1f} million years"
        if log_y < math.log(1e12):
            return f"{math.exp(log_y - math.log(1e9)):.1f} billion years"

        # astronomical: use power-of-ten format
        log10y = log_y / math.log(10.0)
        return f"~10^{log10y:.1f} years"
    except OverflowError:
        log10y = log_s / math.log(10.0) - math.log(SECS_PER_YEAR)/math.log(10.0)
        return f"~10^{log10y:.1f} years"

def estimate_exact_times(n: int, ops_per_sec: float = 1e8):
    """
    Return humanized estimates for:
      - brute-force permutations ~ n!
      - bitmask DP               ~ n^2 * 2^n
    Computed fully in log-space. Returns (bf_str, dp_str) in years.
    """
    try:
        if n <= 1:
            return ("0.0 years", "0.0 years")

        log_ops = math.log(ops_per_sec)

        # ln(n!), ln(seconds) = ln(n!) - ln(ops/sec)
        log_bf_states = math.lgamma(n + 1.0)
        log_bf_sec    = log_bf_states - log_ops

        # ln(n^2 * 2^n) = 2 ln n + n ln 2
        log_dp_states = 2.0 * math.log(n) + n * math.log(2.0)
        log_dp_sec    = log_dp_states - log_ops

        return (_humanize_from_log_years(log_bf_sec),
                _humanize_from_log_years(log_dp_sec))
    except Exception:
        return ("N/A", "N/A")

def safe_estimate_exact_times(n: int, ops_per_sec: float = 1e8) -> tuple[str, str]:
    """
    Wrapper that guarantees a 2-tuple (bf, dp) in years even if errors occur.
    """
    res = estimate_exact_times(n, ops_per_sec)
    if not isinstance(res, tuple) or len(res) != 2:
        return ("N/A", "N/A")
    return res

# ----------------------------
# Metrics
# ----------------------------

def base_counts(seq: str) -> Dict[str, int]:
    c = Counter(seq)
    return {nt: c.get(nt, 0) for nt in "ACGT"}

def gc_pct(seq: str) -> float:
    if not seq:
        return 0.0
    c = Counter(seq)
    return 100.0 * (c.get("G", 0) + c.get("C", 0)) / len(seq)

def kmer_frequencies(seq: str, k: int, top: int = 10) -> List[Tuple[str, int]]:
    if k <= 0 or k > len(seq):
        return []
    counts = Counter(seq[i:i+k] for i in range(len(seq) - k + 1))
    return sorted(counts.items(), key=lambda x: (-x[1], x[0]))[:top]

# ----------------------------
# Report
# ----------------------------

def do_report(fastq: str, k_greedy: int, k_db: int, expected_len: int, kmer_k: int, exact_cap: int):
    reads = read_fastq(fastq)
    uniq = len(set(reads))
    lens = sorted({len(r) for r in reads})

    print("\n==============================")
    print("GENOME ASSEMBLY REPORT")
    print("==============================\n")

    print("Overall Information about the Data")
    print("----------------------------------")
    print(f"- Reads loaded: {len(reads)}")
    print(f"- Unique reads: {uniq}")
    print(f"- Read lengths: {lens}")
    print(f"- Expected genome length: {expected_len}\n")

    # Greedy
    t0 = time.perf_counter()
    contig_g, stats_g = assemble_greedy_with_stats(reads, k_start=k_greedy)
    t1 = time.perf_counter()
    min_ov = min(stats_g["overlaps_used"]) if stats_g["overlaps_used"] else 0
    avg_ov = sum(stats_g["overlaps_used"]) / len(stats_g["overlaps_used"]) if stats_g["overlaps_used"] else 0
    max_ov = max(stats_g["overlaps_used"]) if stats_g["overlaps_used"] else 0

    print("Greedy Overlap Assembly")
    print("-----------------------")
    print(f"- Contig length: {len(contig_g)} (expected {expected_len})")
    print(f"- Runtime (s): {t1 - t0:.3f}")
    print(f"- Merges: {stats_g['merges']}")
    print(f"- k_start: {stats_g['k_start']}  k_final: {stats_g['k_final']}  relaxations: {stats_g['k_relaxations']}")
    print(f"- Overlap sizes: min={min_ov}, avg={avg_ov:.2f}, max={max_ov}\n")

    # de Bruijn
    t2 = time.perf_counter()
    contig_d = assemble_debruijn(reads, k=k_db)
    t3 = time.perf_counter()

    print("de Bruijn Assembly")
    print("------------------")
    print(f"- Contig length: {len(contig_d)} (expected {expected_len})")
    print(f"- Runtime (s): {t3 - t2:.3f}")
    print(f"- k: {k_db}\n")

    # Exact SCS (DP) on reduced set; if too large, provide estimates
    print("Exact SCS (DP)")
    print("--------------")
    reduced = remove_contained(list(dict.fromkeys(reads)))  # dedup + remove contained
    n_reduced = len(reduced)
    print(f"- After duplicate/containment reduction: {n_reduced} sequences")
    bf_est, dp_est = estimate_exact_times(n_reduced)
    if n_reduced <= exact_cap:
        t4 = time.perf_counter()
        scs_str = exact_scs_dp(reduced)
        t5 = time.perf_counter()
        print(f"- DP feasible: YES (cap {exact_cap})")
        print(f"- SCS length: {len(scs_str)}")
        print(f"- Runtime (s): {t5 - t4:.3f}")
        print(f"- Reference scale (n={n_reduced}): brute-force≈{bf_est}, dp≈{dp_est}\n")
        contig_x = scs_str
        time_x = t5 - t4
        exact_feasible = True
    else:
        # Too large: print *estimated* times for brute-force and DP
        print(f"- DP feasible: NO (cap {exact_cap})")
        print(f"- Estimated runtime at n={n_reduced}:")
        print(f"  - brute-force permutations (n!) ~ {bf_est}")
        print(f"  - bitmask DP (n^2·2^n)         ~ {dp_est}\n")
        contig_x = ""
        time_x = 0.0
        exact_feasible = False

    # Base composition & k-mers on the longest assembled contig (from practical methods + exact if done)
    longest = contig_g
    longest_tag = "Greedy"
    if len(contig_d) > len(longest):
        longest = contig_d
        longest_tag = "de Bruijn"
    if exact_feasible and len(contig_x) > len(longest):
        longest = contig_x
        longest_tag = "Exact SCS (DP)"

    counts = base_counts(longest)
    print("Base Composition (Longest Contig)")
    print("---------------------------------")
    print(f"- Source: {longest_tag}")
    print(f"- Length: {len(longest)}")
    print(f"- A: {counts.get('A',0)}, C: {counts.get('C',0)}, G: {counts.get('G',0)}, T: {counts.get('T',0)}")
    print(f"- GC%: {gc_pct(longest):.2f}\n")

    print("Top k-mers")
    print("----------")
    top = kmer_frequencies(longest, kmer_k, top=10)
    for mer, cnt in top:
        print(f"- {mer}: {cnt}")
    print()

    # Results summary table (include Exact row with N/A if infeasible)
    print("Results Summary")
    print("---------------")
    print("Method             Length    AbsError    Time(s)")
    rows: List[Tuple[str, object, object, object]] = []
    rows.append(("Greedy",    len(contig_g),  abs(len(contig_g) - expected_len),  t1 - t0))
    rows.append(("de Bruijn", len(contig_d),  abs(len(contig_d) - expected_len),  t3 - t2))
    if exact_feasible:
        rows.append(("Exact SCS (DP)", len(contig_x), abs(len(contig_x) - expected_len), time_x))
    else:
        rows.append(("Exact SCS (DP)", "N/A", "N/A", "N/A"))

    def _fmt_num(x, width):
        if isinstance(x, (int, float)):
            return f"{x:{width}d}" if isinstance(x, int) else f"{x:{width}.3f}"
        return f"{str(x):>{width}}"

    for m, L, err, t in rows:
        L_str   = _fmt_num(L,   8)
        err_str = _fmt_num(err, 9)
        t_str   = _fmt_num(t,   8)
        print(f"{m:<16} {L_str} {err_str} {t_str}")
    print()

    # Recommendation: prefer smallest numeric AbsError, then fastest time
    def err_key(r):
        err = r[2]
        return (10**12 if err == "N/A" else int(err), r[3])
    best = sorted(rows, key=err_key)[0]
    print("Recommendation")
    print("--------------")
    print(f"Best method: {best[0]}")
    print(f"Length: {best[1]}, AbsError: {best[2]}, Time(s): {best[3]:.3f}")

# ----------------------------
# CLI
# ----------------------------

def cli():
    import argparse
    p = argparse.ArgumentParser(description="Genome assembly report with Greedy / de Bruijn / Exact SCS (with time estimates)")
    p.add_argument("report", help="run report", nargs="?")
    p.add_argument("--fastq", type=str, default="reads.fq", help="Path to FASTQ (e.g., reads.fq)")
    p.add_argument("--k", type=int, default=30, help="initial k for greedy")
    p.add_argument("--kdb", type=int, default=31, help="k for de Bruijn")
    p.add_argument("--expected", type=int, default=15894, help="expected genome length for error metric")
    p.add_argument("--kmer", type=int, default=6, help="k for top k-mers on longest contig")
    p.add_argument("--exact_cap", type=int, default=22, help="max reduced set size for exact DP run")
    args = p.parse_args()
    do_report(args.fastq, args.k, args.kdb, args.expected, args.kmer, args.exact_cap)

if __name__ == "__main__":
    cli()
