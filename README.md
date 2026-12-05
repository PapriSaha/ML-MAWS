# ML-MAWS: Alignment-Free Maximum Likelihood Phylogeny Estimation Using Minimal Absent Words

**ML-MAWS** is an alignment-free phylogenetic inference tool that extracts Minimal Absent Words (MAWs) in linear time using a suffix automaton, selects informative MAW lengths via Shannon entropy maximization, encodes presence/absence patterns into a variable binary character matrix, and estimates maximum likelihood (ML) phylogenies with per-branch bootstrap support under the Lewis Mkv model with ascertainment bias correction (`MFP+ASC`).

> **Note:** ML-MAWS complements fast distance-based alignment-free tools (e.g., Mash, *andi*, CD-MAWS) by providing model-based inference and per-branch statistical confidence (bootstrap support) within the MAW feature space.

---

## Method Overview

ML-MAWS operates in five stages:

1. **Input Processing (`FastaReader`)** — Parses either a directory of per-species FASTA files or a single multi-FASTA file, removes ambiguous bases (retaining `{A, C, G, T}`), and computes sequence statistics ($\bar{n}, m$).
2. **MAW Extraction (`SuffixAutomaton`, `MAWExtractor`)** — Builds an online suffix automaton in $\mathcal{O}(|s_i|)$ time and space per species to enumerate lexicographically sorted MAWs. Optionally applies **strand-aware intersection filtering** (`--strand`), retaining only MAWs absent from both forward and reverse-complement strands.
3. **Entropy-Based Length Selection (`EntropySelector`)** — Searches an adaptive length range $[\ell_{\min}, \ell_{\max}]$ derived from average sequence length and aggregates the top-$k$ MAW lengths maximizing normalized Shannon entropy.
4. **Binary Character Matrix Construction (`MatrixBuilder`)** — Performs a two-pointer merge over sorted MAW sets to construct a variable-only binary matrix, applying parsimony-informative character capping (`--max-chars`, default `50000`) and exporting relaxed PHYLIP (`ml_maws_matrix.phy`) and TSV (`ml_maws_matrix.tsv`) formats.
5. **Maximum Likelihood Inference (`main.cpp`)** — Estimates the phylogenetic tree and branch support via **IQ-TREE** (`-st BIN -m MFP+ASC -bb 1000`) or **RAxML** (`BINGAMMA`), outputting `ML_MAWS_tree.newick`.

---

## Repository Structure

```text
.
├── src/                                  # C++17 source code (OpenMP-parallelized)
│   ├── SuffixAutomaton.h / .cpp          # Linear-time suffix automaton construction
│   ├── MAWExtractor.h / .cpp             # MAW enumeration & strand-aware filtering
│   ├── FastaReader.h / .cpp              # Multi-FASTA / directory FASTA parser
│   ├── EntropySelector.h / .cpp          # Adaptive range & Shannon entropy selection
│   ├── MatrixBuilder.h / .cpp            # Binary matrix construction, capping & PHYLIP/TSV export
│   ├── ComplexityTracker.h               # Per-step wall-clock time & peak RSS tracking
│   └── main.cpp                          # 5-stage CLI orchestrator
├── scripts/
│   ├── ml_maws.sh                        # End-to-end wrapper script
│   ├── download_datasets.sh              # Download NCBI viral/mitochondrial datasets
│   ├── install_baselines.sh              # Install baseline alignment-free tools
│   ├── run_baselines.sh                  # Run baselines on a single dataset
│   ├── run_all_benchmarks.sh             # Run baselines across all benchmark datasets
│   ├── run_remaining.sh                  # Run remaining benchmark subsets
│   ├── run_combined_tree.sh              # Combined multi-dataset tree experiment
│   ├── setup_peafowl_iqtree.sh           # Setup Peafowl + IQ-TREE controlled comparison
│   ├── run_peafowl_iqtree.sh             # Run Peafowl + IQ-TREE on a single dataset
│   ├── run_peafowl_all_datasets.sh       # Run Peafowl + IQ-TREE across AFproject datasets
│   ├── dist_to_nj.py                     # Convert distance matrices to Neighbor-Joining trees
│   ├── evaluate.py                       # Compute nRF, nQD, and bootstrap support metrics
│   ├── compare_trees.py                  # Quick tree topology comparison utility
│   ├── plot_baseline_comparisons.py      # Generate baseline comparison plots
│   └── plot_trees.py                     # Render top-down phylogenetic tree figures
├── build/                                # Compiled object files (.o)
└── README.md
```

---

## Requirements

### C++ Compilation
- **GCC 11+** (or Clang with C++17 and OpenMP support)

### ML Tree Inference (at least one required unless `--no-raxml` is used)
- **IQ-TREE 2 / 3** (`iqtree2` in `PATH`) — recommended (`--iqtree`, uses `MFP+ASC` + 1,000 UFBoot2 replicates)
- **RAxML** (`raxmlHPC` or `raxmlHPC-PTHREADS` in `PATH`) — default when `--iqtree` is omitted

### Python Evaluation & Plotting (optional)
```bash
pip install dendropy numpy pandas matplotlib seaborn biopython
```

---

## Building from Source

Compile the `ml-maws` binary directly with `g++`:

```bash
g++ -std=c++17 -O3 -Wall -Wextra -fopenmp -march=native \
    src/SuffixAutomaton.cpp \
    src/MAWExtractor.cpp \
    src/FastaReader.cpp \
    src/MatrixBuilder.cpp \
    src/EntropySelector.cpp \
    src/main.cpp \
    -o ml-maws -lstdc++fs -fopenmp
```

Verify the build:
```bash
./ml-maws --help
```

---

## Usage

### Basic Execution

```bash
./ml-maws -i <input_dir_or_fasta> -o <output_dir> [options]
```

**Recommended presets based on genome type:**
- **Bacterial / double-stranded nuclear genomes** (enables strand-aware filtering to remove replication-bias asymmetry):
  ```bash
  ./ml-maws -i path/to/bacterial_fastas -o results/bacterial --strand --iqtree --threads 8
  ```
- **Mitochondrial / single-stranded viral genomes** (omits `--strand`, preserving strand-specific signal):
  ```bash
  ./ml-maws -i path/to/mtdna_fastas -o results/mtdna --iqtree --threads 8
  ```
- **Matrix generation only** (skip ML tree search):
  ```bash
  ./ml-maws -i path/to/fastas -o results/matrix_only --strand --no-raxml
  ```

Or via the wrapper script:
```bash
bash scripts/ml_maws.sh -i path/to/fastas -o results/run1 --strand --iqtree -t 8
```

### CLI Options

| Flag | Description | Default |
| :--- | :--- | :--- |
| `-i <path>` | Input directory of FASTA files or single multi-FASTA file *(required)* | — |
| `-o <path>` | Output directory | `./ml_maws_output` |
| `-l <int>` | Fixed MAW length (`0` = automatic entropy-based selection) | `0` |
| `--lmin <int>` | Minimum MAW length for entropy search (when `--no-adaptive` is set) | `3` |
| `--lmax <int>` | Maximum MAW length for entropy search (when `--no-adaptive` is set) | `12` |
| `--strand` | Enable strand-aware intersection filtering (forward $\cap$ reverse complement) | `false` |
| `--no-adaptive` | Disable adaptive $[\ell_{\min}, \ell_{\max}]$ sizing based on sequence length | adaptive on |
| `--no-multi` | Use single best length instead of top-$k$ multi-length aggregation | multi-length on |
| `--topk <int>` | Number of top-entropy lengths to aggregate in multi-length mode | `3` |
| `--max-chars <n>` | Maximum parsimony-informative characters retained (`0` = unlimited) | `50000` |
| `--iqtree` | Use IQ-TREE (`-st BIN -m MFP+ASC -bb 1000`) instead of RAxML | `false` (RAxML) |
| `--fast` | Enable fast ML mode (`-fast` in IQ-TREE / reduced bootstrap in RAxML) | auto for $>50$ taxa |
| `--no-raxml` | Skip ML inference and export PHYLIP/TSV character matrix only | `false` |
| `--threads <n>` | Number of CPU threads for ML inference | `4` |
| `-h, --help` | Print help message | — |

### Output Files

| File | Description |
| :--- | :--- |
| `ml_maws_matrix.phy` | Variable binary character matrix in relaxed PHYLIP format |
| `ml_maws_matrix.tsv` | Binary character matrix in tab-separated format |
| `entropy_results.tsv` | Candidate MAW lengths, character counts, and normalized Shannon entropy |
| `complexity_report.json` | Per-stage runtime, peak memory (MB), and complexity metadata |
| `ML_MAWS_tree.newick` | Final inferred ML tree in Newick format with branch support values |

---

## Reproducing Benchmarks & Evaluation

### 1. Benchmark Datasets (14 total)

| Suite | Datasets | Taxa | Avg. Length |
| :--- | :--- | :--- | :--- |
| **AFproject** (9) | Fish mtDNA, *E. coli* / *Shigella*, *E. coli* / *Shigella* HGT, *Yersinia* HGT, Simulated HGT (0, 250, 500, 750, 1000) | 8–33 | 16.6 kb – 5.0 Mb |
| **NCBI GenBank** (5) | Coronavirus, Ebolavirus, Influenza, Mammal mtDNA, Rhinovirus | 34–116 | 7.2 kb – 30 kb |

Download NCBI datasets:
```bash
bash scripts/download_datasets.sh
```

### 2. Evaluate Trees (nRF, nQD, Bootstrap Support)

```bash
python3 scripts/evaluate.py --ref path/to/reference.newick --est results/run1/ML_MAWS_tree.newick
```

Or run batch evaluation across a results directory:
```bash
python3 scripts/evaluate.py --results-dir benchmark/results
```

### 3. Controlled Comparison with Peafowl + IQ-TREE

To compare MAW features against $k$-mer features under the same IQ-TREE (`GTR2+ASC`) inference framework:
```bash
bash scripts/setup_peafowl_iqtree.sh
bash scripts/run_peafowl_all_datasets.sh
```

---

## Citation & References

If you use ML-MAWS in your research, please cite our manuscript:

> Saha, P., Das, S. K., Sarkar, A., & Hasan, M. M. *ML-MAWS: Alignment-Free Maximum Likelihood Phylogeny Estimation Using Minimal Absent Words*.

### Key Related Work
- **CD-MAWS (Suffix Automaton):** Ehsan, M. T., Mosaddek, S. S. B., & Rahman, M. S. (2025). An efficient implementation of cosine distance on minimal absent word sets using suffix automata. *WALCOM*, pp. 180–195.
- **Minimal Absent Words:** Chairungsee, S., & Crochemore, M. (2012). Using minimal absent words to build phylogeny. *Theoretical Computer Science*, 450, 109–116.
- **Mkv Model & Ascertainment Bias:** Lewis, P. O. (2001). A likelihood approach to estimating phylogeny from discrete morphological character data. *Systematic Biology*, 50(6), 913–925.
- **Peafowl:** Zahin, T., Abrar, M. H., Jewel, M. R., Tasnim, T., Bayzid, M. S., & Rahman, A. (2025). An alignment-free method for phylogeny estimation using maximum likelihood. *BMC Bioinformatics*, 26(1), 77.
- **IQ-TREE 2:** Minh, B. Q., et al. (2020). IQ-TREE 2: New models and efficient methods for phylogenetic inference in the genomic era. *Molecular Biology and Evolution*, 37(5), 1530–1534.
- **RAxML:** Stamatakis, A. (2014). RAxML version 8: A tool for phylogenetic analysis and post-analysis of large phylogenies. *Bioinformatics*, 30(9), 1312–1313.

---

## License

This project is released under the Apache-2.0 License.
