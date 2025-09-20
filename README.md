# Bioinformatics Algorithms

This repository contains a collection of **Python implementations of classic bioinformatics algorithms**, each packaged with example datasets.  
Modules can be run independently, and each folder is self-contained with the necessary input files.

---

## 📂 Repository Structure

### 1. `genome_pattern_search/`
**Exact and approximate string search in genomes.**

- Naive exact search  
- Boyer–Moore exact search (bad character + good suffix)  
- Approximate search using pigeonhole indexing + Hamming ≤ e  

**Files:**  
- `genome_pattern_search.py` — main script  
- `bm_preproc.py` — helper for Boyer–Moore preprocessing  
- `reads.fasta` — input dataset  

**Reports:**  
- Matches found  
- Alignment counts and reductions  
- Comparisons per alignment  
- Runtime differences between naive and Boyer–Moore  

---

### 2. `approximate_matching_and_overlap_graphs/`
**Approximate pattern matching and graph-based sequence analysis.**

- Approximate pattern matching with edit distance  
- Overlap graph construction from sequencing reads  

**Files:**  
- `approximate_matching_and_overlap_graphs.py` — main script  
- `reads.fasta` — genome excerpt  
- `reads.fastq` — sequencing reads  

**Reports:**  
- Edit distances for approximate matches  
- Overlap edges and nodes with out-degree  
- Top k-mers in the read set  

---

### 3. `genome_assembly_methods/`
**Comparative genome assembly strategies.**

- Greedy overlap assembly  
- De Bruijn graph assembly  
- Exact shortest common superstring (subset)  

**Files:**  
- `genome_assembly_methods.py` — main script  
- `reads.fq` — example reads  

**Reports:**  
- Assembly length vs expected genome size  
- Base composition and GC%  
- Top k-mers  
- Runtime and efficiency comparisons  

---

## 🚀 Running the Modules

Each module is self-contained.  
Navigate into a folder and run its script:

```bash
cd genome_pattern_search
python genome_pattern_search.py
```

Scripts accept optional parameters (`--help` for details).  
Example:

```bash
python genome_pattern_search.py --fasta reads.fasta --pattern ATCGTACG...
```

---

## 🔍 Why This Repository

This project demonstrates:
- Implementation of **fundamental bioinformatics algorithms** in Python  
- **Comparative analysis** between multiple methods for the same problem  
- Use of **metrics and runtime profiling** to evaluate efficiency  
- Breadth across string search, overlap graphs, and genome assembly  

It is intended as both a **learning toolkit** and a **portfolio project** showcasing algorithmic thinking in computational biology.

---

## 📖 Dependencies
- Python 3.8+  
- Standard library only (`argparse`, `collections`, `bisect`, `time`, etc.)  

No external packages are required.
