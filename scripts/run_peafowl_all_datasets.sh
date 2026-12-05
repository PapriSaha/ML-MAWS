#!/bin/bash
# ============================================================
# run_peafowl_all_datasets.sh — Run Peafowl+IQ-TREE on all 9 AFproject datasets
#
# PURPOSE: Address Reviewer 2 Comment R2-3:
#   "The results section must include a comparison to Peafowl...
#    This comparison should use the same ML estimation tool for
#    either pipeline, IQ-Tree or RAxML."
#
# This script runs Peafowl with IQ-TREE (MFP+ASC, UFBoot2 1000)
# on all 9 AFproject benchmark datasets and collects nRF, bootstrap,
# and timing results for inclusion in the revised paper.
#
# PREREQUISITES:
#   1. Run: bash scripts/install_baselines.sh  (installs jellyfish, compiles Peafowl)
#   2. Ensure iqtree2 is installed: apt-get install -y iqtree  OR download from iqtree.org
#   3. Ensure main_script_iqtree.sh is in references/Peafowl-repo/Peafowl/SingleTree/
#
# USAGE:
#   bash scripts/run_peafowl_all_datasets.sh [threads]
#
# OUTPUT:
#   benchmark/results/peafowl_iqtree_summary.tsv  — consolidated results
#   benchmark/results/<dataset>/Peafowl-IQTree/    — per-dataset trees and logs
# ============================================================

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PROJECT_DIR="${SCRIPT_DIR}/.."
RESULTS_DIR="${PROJECT_DIR}/benchmark/results"
DATA_DIR="${PROJECT_DIR}/ML-MAWS-Data"
THREADS=${1:-4}

echo "============================================================"
echo "  Peafowl + IQ-TREE — Full Benchmark Run"
echo "  Threads: $THREADS"
echo "============================================================"
echo ""

# Check prerequisites
for cmd in jellyfish iqtree2 g++ python3; do
    if ! command -v "$cmd" &>/dev/null; then
        echo "ERROR: $cmd not found."
        if [ "$cmd" = "iqtree2" ]; then
            echo "  Install with: sudo apt-get install -y iqtree"
            echo "  Or download from: http://www.iqtree.org/"
        elif [ "$cmd" = "jellyfish" ]; then
            echo "  Install with: bash scripts/install_baselines.sh"
        fi
        exit 1
    fi
done

# Summary results file
SUMMARY="${RESULTS_DIR}/peafowl_iqtree_summary.tsv"
echo -e "Dataset\tnRF\tAvg_Bootstrap\tPct_ge70\tTime_s\tMemory_MB\tOptimal_k" > "$SUMMARY"

# ============================================================
# Dataset mapping: name → fasta directory, reference tree
# Path mapping matches run_all_benchmarks.sh conventions.
# DATA_DIR points to the ML-MAWS-Data folder (on Colab: /content/drive/MyDrive/ML-MAWS-Data)
# RESULTS_DIR/benchmark contains reference.newick files
# ============================================================
declare -A DATASETS
declare -A REF_TREES

# AFproject datasets — actual directory names in ML-MAWS-Data
DATASETS[fish-mtdna]="${DATA_DIR}/fish_mtDNA"
DATASETS[ecoli-shigella]="${DATA_DIR}/ecoli-shigella"
DATASETS[ecoli-shigella-hgt]="${DATA_DIR}/ecoli_shigella(HGT)"
DATASETS[yersinia-hgt]="${DATA_DIR}/yersinia-HGT"
DATASETS[simulated-hgt-0]="${DATA_DIR}/simulated-HGT/hgt_0"
DATASETS[simulated-hgt-250]="${DATA_DIR}/simulated-HGT/hgt_250"
DATASETS[simulated-hgt-500]="${DATA_DIR}/simulated-HGT/hgt_500"
DATASETS[simulated-hgt-750]="${DATA_DIR}/simulated-HGT/hgt_750"
DATASETS[simulated-hgt-1000]="${DATA_DIR}/simulated-HGT/hgt_1000"

# Reference trees live under benchmark/results/<ds_name>/reference.newick
BENCH_DIR="${PROJECT_DIR}/benchmark/results"
REF_TREES[fish-mtdna]="${BENCH_DIR}/fish-mtdna/reference.newick"
REF_TREES[ecoli-shigella]="${BENCH_DIR}/ecoli-shigella/reference.newick"
REF_TREES[ecoli-shigella-hgt]="${BENCH_DIR}/ecoli-shigella-hgt/reference.newick"
REF_TREES[yersinia-hgt]="${BENCH_DIR}/yersinia-hgt/reference.newick"
REF_TREES[simulated-hgt-0]="${BENCH_DIR}/simulated-hgt-0/reference.newick"
REF_TREES[simulated-hgt-250]="${BENCH_DIR}/simulated-hgt-250/reference.newick"
REF_TREES[simulated-hgt-500]="${BENCH_DIR}/simulated-hgt-500/reference.newick"
REF_TREES[simulated-hgt-750]="${BENCH_DIR}/simulated-hgt-750/reference.newick"
REF_TREES[simulated-hgt-1000]="${BENCH_DIR}/simulated-hgt-1000/reference.newick"

# Run on each dataset
for ds_name in fish-mtdna ecoli-shigella ecoli-shigella-hgt yersinia-hgt \
               simulated-hgt-0 simulated-hgt-250 simulated-hgt-500 \
               simulated-hgt-750 simulated-hgt-1000; do

    ds_input="${DATASETS[$ds_name]}"
    ds_ref="${REF_TREES[$ds_name]}"
    ds_output="${RESULTS_DIR}/${ds_name}/Peafowl-IQTree"

    echo ""
    echo "------------------------------------------------------------"
    echo "  Dataset: $ds_name"
    echo "------------------------------------------------------------"

    # Check if dataset directory exists
    if [ ! -d "$ds_input" ]; then
        echo "  SKIPPED — dataset directory not found: $ds_input"
        echo "  (Update the path in this script or download the dataset)"
        echo -e "${ds_name}\tSKIPPED\tN/A\tN/A\tN/A\tN/A\tN/A" >> "$SUMMARY"
        continue
    fi

    # Check if already completed
    if [ -f "$ds_output/tree.newick" ]; then
        echo "  SKIPPED — already completed (tree exists at $ds_output/tree.newick)"
        echo "  To re-run, delete: rm -rf $ds_output"
        # Still compute metrics for the summary
        python3 -c "
import dendropy, re
from dendropy.calculate import treecompare
tns = dendropy.TaxonNamespace()
ref = dendropy.Tree.get(path='$ds_ref', schema='newick', taxon_namespace=tns, rooting='default-unrooted')
est = dendropy.Tree.get(path='$ds_output/tree.newick', schema='newick', taxon_namespace=tns, rooting='default-unrooted')
rf = treecompare.symmetric_difference(ref, est)
n = len(tns); max_rf = 2*(n-3)
nrf = rf/max_rf if max_rf > 0 else 0.0
with open('$ds_output/tree.newick') as f: tree_str = f.read()
vals = [float(v) for v in re.findall(r'\)(\d+(?:\.\d+)?)(?=[,:;\)])', tree_str) if 0 < float(v) <= 100]
avg_bs = sum(vals)/len(vals) if vals else 0.0
pct_70 = 100*sum(1 for v in vals if v >= 70)/len(vals) if vals else 0.0
print(f'${ds_name}\t{nrf:.4f}\t{avg_bs:.1f}\t{pct_70:.1f}\texisting\tN/A\tN/A')
" 2>/dev/null >> "$SUMMARY" || echo -e "${ds_name}\texisting\tN/A\tN/A\tN/A\tN/A\tN/A" >> "$SUMMARY"
        continue
    fi

    mkdir -p "$ds_output"

    # Run Peafowl with IQ-TREE
    REF_ARG=""
    if [ -f "$ds_ref" ]; then
        REF_ARG="--ref $ds_ref"
    fi

    bash "$SCRIPT_DIR/run_peafowl_iqtree.sh" \
        -i "$ds_input" \
        -o "$ds_output" \
        $REF_ARG \
        -t "$THREADS" 2>&1 | tee "$ds_output/run.log"

    # Extract results for summary
    if [ -f "$ds_output/tree.newick" ] && [ -f "$ds_ref" ]; then
        python3 -c "
import dendropy, re
from dendropy.calculate import treecompare
tns = dendropy.TaxonNamespace()
ref = dendropy.Tree.get(path='$ds_ref', schema='newick', taxon_namespace=tns, rooting='default-unrooted')
est = dendropy.Tree.get(path='$ds_output/tree.newick', schema='newick', taxon_namespace=tns, rooting='default-unrooted')
rf = treecompare.symmetric_difference(ref, est)
n = len(tns); max_rf = 2*(n-3)
nrf = rf/max_rf if max_rf > 0 else 0.0
with open('$ds_output/tree.newick') as f: tree_str = f.read()
vals = [float(v) for v in re.findall(r'\)(\d+(?:\.\d+)?)(?=[,:;\)])', tree_str) if 0 < float(v) <= 100]
avg_bs = sum(vals)/len(vals) if vals else 0.0
pct_70 = 100*sum(1 for v in vals if v >= 70)/len(vals) if vals else 0.0
# Extract optimal k from run log
import subprocess
k_line = subprocess.run(['grep', 'k-mer size:', '$ds_output/run.log'], capture_output=True, text=True).stdout
opt_k = k_line.strip().split(':')[-1].strip() if k_line else 'N/A'
print(f'${ds_name}\t{nrf:.4f}\t{avg_bs:.1f}\t{pct_70:.1f}\tN/A\tN/A\t{opt_k}')
" 2>/dev/null >> "$SUMMARY" || echo -e "${ds_name}\tERROR\tN/A\tN/A\tN/A\tN/A\tN/A" >> "$SUMMARY"
    else
        echo -e "${ds_name}\tERROR\tN/A\tN/A\tN/A\tN/A\tN/A" >> "$SUMMARY"
    fi
done

echo ""
echo "============================================================"
echo "  PEAFOWL + IQ-TREE — SUMMARY RESULTS"
echo "============================================================"
echo ""
column -t -s $'\t' "$SUMMARY"
echo ""
echo "Full results saved to: $SUMMARY"
echo ""
echo "Next steps:"
echo "  1. Add Peafowl-IQTree column to Table 3 in the paper"
echo "  2. Add Peafowl-IQTree bars to Figures 3 and 4"
echo "  3. Run: python3 scripts/generate_paper_figures.py  (to regenerate figures)"
