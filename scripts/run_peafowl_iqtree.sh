#!/bin/bash
# ============================================================
# run_peafowl_iqtree.sh — Run Peafowl with IQ-TREE on a dataset
#
# Runs the entire Peafowl pipeline in /tmp (local SSD) to avoid
# Google Drive FUSE latency issues, then copies results back.
# ============================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PROJECT_DIR="${SCRIPT_DIR}/.."
PEAFOWL_DIR="${PROJECT_DIR}/references/Peafowl-repo/Peafowl/SingleTree"
THREADS=4

# Parse arguments
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i) INPUT_DIR="$2"; shift 2 ;;
        -o) OUTPUT_DIR="$2"; shift 2 ;;
        --ref) REF_TREE="$2"; shift 2 ;;
        -t) THREADS="$2"; shift 2 ;;
        *) shift ;;
    esac
done

if [ -z "${INPUT_DIR:-}" ] || [ -z "${OUTPUT_DIR:-}" ]; then
    echo "Usage: $0 -i <input_dir> -o <output_dir> --ref <ref.newick> [-t threads]"
    exit 1
fi

# Convert to absolute paths
INPUT_DIR="$(cd "$INPUT_DIR" && pwd)"
mkdir -p "$OUTPUT_DIR"
OUTPUT_DIR="$(cd "$OUTPUT_DIR" && pwd)"
if [ -n "${REF_TREE:-}" ] && [ -f "$REF_TREE" ]; then
    REF_TREE="$(cd "$(dirname "$REF_TREE")" && pwd)/$(basename "$REF_TREE")"
fi

# Check dependencies
for cmd in jellyfish iqtree2 g++; do
    if ! command -v "$cmd" &>/dev/null; then
        echo "ERROR: $cmd not found."
        exit 1
    fi
done

# Count species
shopt -s nullglob
FASTA_FILES=("$INPUT_DIR"/*.fasta "$INPUT_DIR"/*.fa "$INPUT_DIR"/*.fna)
shopt -u nullglob
NUM_SPECIES=${#FASTA_FILES[@]}

if [ "$NUM_SPECIES" -eq 0 ]; then
    echo "ERROR: No FASTA files found in $INPUT_DIR"
    exit 1
fi

echo ""
echo "============================================================"
echo "  Peafowl + IQ-TREE (${NUM_SPECIES} species, ${THREADS} threads)"
echo "  Input:  $INPUT_DIR"
echo "  Output: $OUTPUT_DIR"
echo "============================================================"

# ============================================================
# Work entirely in /tmp (local SSD) to avoid Drive FUSE issues
# ============================================================
WORK="/tmp/peafowl_$$"
mkdir -p "$WORK"
echo "  Working directory: $WORK"

# Copy Peafowl scripts and sources to /tmp
cp "$PEAFOWL_DIR/main_script_iqtree.sh" "$WORK/"
cp "$PEAFOWL_DIR/differentKmerEntropy.sh" "$WORK/"
cp "$PEAFOWL_DIR/final_run.sh" "$WORK/"
cp "$PEAFOWL_DIR/transpose.sh" "$WORK/"
cp "$PEAFOWL_DIR/kmerMerge.cpp" "$WORK/"
cp "$PEAFOWL_DIR/entropy.cpp" "$WORK/"
cp "$PEAFOWL_DIR/findMaxEntropy.cpp" "$WORK/"
chmod +x "$WORK"/*.sh

# Copy FASTA files to a subfolder in /tmp
FASTA_DIR="$WORK/input_data"
mkdir -p "$FASTA_DIR"
for f in "${FASTA_FILES[@]}"; do
    base=$(basename "$f")
    if [[ "$base" == *.fa ]] || [[ "$base" == *.fna ]]; then
        base="${base%.*}.fasta"
    fi
    cp "$f" "$FASTA_DIR/$base"
done
echo "  Copied $NUM_SPECIES FASTA files to local storage"

# Run Peafowl from /tmp with relative path
START=$(date +%s)
cd "$WORK"
bash main_script_iqtree.sh "dummy" "$THREADS" "input_data" 1 2>&1 || true
END=$(date +%s)
ELAPSED=$(( END - START ))

# Find the result tree
RESULT_DIR="$WORK/input_data_Result"
TREE_FILE=$(find "$RESULT_DIR" -name "Result_unrooted_tree_Kmer_*.newick" 2>/dev/null | head -1)

if [ -n "$TREE_FILE" ] && [ -f "$TREE_FILE" ]; then
    # Copy tree back to Drive output
    cp "$TREE_FILE" "$OUTPUT_DIR/tree.newick"
    # Also save the log
    cp "$RESULT_DIR/entropyRandomOutput.txt" "$OUTPUT_DIR/" 2>/dev/null || true
    echo ""
    echo "  Tree saved to: $OUTPUT_DIR/tree.newick"
    echo "  Time: ${ELAPSED}s"

    # Compute metrics if reference tree available
    if [ -n "${REF_TREE:-}" ] && [ -f "$REF_TREE" ]; then
        python3 -c "
import dendropy, re
from dendropy.calculate import treecompare
tns = dendropy.TaxonNamespace()
ref = dendropy.Tree.get(path='$REF_TREE', schema='newick', taxon_namespace=tns, rooting='default-unrooted')
est = dendropy.Tree.get(path='$OUTPUT_DIR/tree.newick', schema='newick', taxon_namespace=tns, rooting='default-unrooted')
rf = treecompare.symmetric_difference(ref, est)
mx = 2*(len(tns)-3)
nrf = rf/mx if mx > 0 else 0.0
with open('$OUTPUT_DIR/tree.newick') as f: ts = f.read()
vals = [float(v) for v in re.findall(r'\)(\d+(?:\.\d+)?)(?=[,:;\)])', ts) if 0 < float(v) <= 100]
ab = sum(vals)/len(vals) if vals else 0.0
p7 = 100*sum(1 for v in vals if v>=70)/len(vals) if vals else 0.0
print(f'  nRF:             {nrf:.4f}')
print(f'  Avg Bootstrap:   {ab:.1f}%')
print(f'  Branches >= 70%: {p7:.1f}%')
" 2>/dev/null || echo "  (metrics computation failed)"
    fi
else
    echo ""
    echo "  ERROR: No tree produced by Peafowl."
    echo "  --- stdout log ---"
    cat "$WORK"/*.log 2>/dev/null || true
    # Save whatever logs exist
    cp "$WORK"/*.log "$OUTPUT_DIR/" 2>/dev/null || true
fi

# Cleanup /tmp
rm -rf "$WORK"

echo ""
echo "Done."
