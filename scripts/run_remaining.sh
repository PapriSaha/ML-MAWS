#!/bin/bash
# ============================================================
# run_remaining.sh - Run ML-MAWS on remaining datasets only
# Skips datasets that already have results in benchmark/results/
#
# Usage on Colab:  !bash scripts/run_remaining.sh
# ============================================================

set -e

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PROJECT_DIR="${SCRIPT_DIR}/.."
ML_MAWS_BIN="${PROJECT_DIR}/ml-maws"
RESULTS_DIR="${PROJECT_DIR}/benchmark/results"
THREADS=$(nproc 2>/dev/null || echo 4)
MAX_CHARS=50000
DRIVE_DATA="/content/drive/MyDrive/ML-MAWS-Data"

# ---- Build if needed ----
cd "$PROJECT_DIR"
if [ ! -f ml-maws ]; then
    echo "[BUILD] Compiling ML-MAWS..."
    make clean && make
fi

mkdir -p "$RESULTS_DIR"

# ---- Helper: run one dataset with all 3 variants ----
run_one() {
    local DS="$1"
    local INPUT="$2"
    local REF_TREE="${3:-}"

    # Skip if already completed (all 3 variants have a tree)
    if [ -f "$RESULTS_DIR/$DS/ml-maws-iqtree/ML_MAWS_tree.newick" ] && \
       [ -f "$RESULTS_DIR/$DS/ml-maws-raxml/ML_MAWS_tree.newick" ] && \
       [ -f "$RESULTS_DIR/$DS/ml-maws-nostrand/ML_MAWS_tree.newick" ]; then
        echo "[SKIP] $DS — already completed"
        return 0
    fi

    echo ""
    echo "============================================"
    echo "  Dataset: $DS"
    echo "  Input:   $INPUT"
    echo "============================================"

    # Variant 1: IQ-TREE + strand
    local OUT="$RESULTS_DIR/$DS/ml-maws-iqtree"
    if [ ! -f "$OUT/ML_MAWS_tree.newick" ]; then
        mkdir -p "$OUT"
        echo "  [RUN] ML-MAWS-IQTree..."
        SECONDS=0
        "$ML_MAWS_BIN" -i "$INPUT" -o "$OUT" \
            --strand --iqtree --max-chars $MAX_CHARS --threads $THREADS \
            2>"$OUT/stderr.log" || true
        echo "    Done in ${SECONDS}s"
    else
        echo "  [SKIP] ML-MAWS-IQTree (exists)"
    fi

    # Variant 2: RAxML + strand
    local OUT2="$RESULTS_DIR/$DS/ml-maws-raxml"
    if [ ! -f "$OUT2/ML_MAWS_tree.newick" ]; then
        mkdir -p "$OUT2"
        echo "  [RUN] ML-MAWS-RAxML..."
        SECONDS=0
        "$ML_MAWS_BIN" -i "$INPUT" -o "$OUT2" \
            --strand --max-chars $MAX_CHARS --threads $THREADS \
            2>"$OUT2/stderr.log" || true
        echo "    Done in ${SECONDS}s"
    else
        echo "  [SKIP] ML-MAWS-RAxML (exists)"
    fi

    # Variant 3: IQ-TREE without strand (ablation)
    local OUT3="$RESULTS_DIR/$DS/ml-maws-nostrand"
    if [ ! -f "$OUT3/ML_MAWS_tree.newick" ]; then
        mkdir -p "$OUT3"
        echo "  [RUN] ML-MAWS-NoStrand..."
        SECONDS=0
        "$ML_MAWS_BIN" -i "$INPUT" -o "$OUT3" \
            --iqtree --max-chars $MAX_CHARS --threads $THREADS \
            2>"$OUT3/stderr.log" || true
        echo "    Done in ${SECONDS}s"
    else
        echo "  [SKIP] ML-MAWS-NoStrand (exists)"
    fi

    # Copy reference tree if provided
    if [ -n "$REF_TREE" ] && [ -f "$REF_TREE" ]; then
        cp "$REF_TREE" "$RESULTS_DIR/$DS/reference.newick"
        echo "  Reference tree copied."
    fi
}

# ============================================================
# Remaining datasets
# ============================================================

echo ""
echo "============================================"
echo "  ML-MAWS: Running REMAINING datasets"
echo "============================================"

# Simulated HGT (3 remaining)
run_one "simulated-hgt-250" "$DRIVE_DATA/simulated-HGT/hgt_250" "$DRIVE_DATA/simulated-HGT/reference.newick"
run_one "simulated-hgt-500" "$DRIVE_DATA/simulated-HGT/hgt_500" "$DRIVE_DATA/simulated-HGT/reference.newick"
run_one "simulated-hgt-750" "$DRIVE_DATA/simulated-HGT/hgt_750" "$DRIVE_DATA/simulated-HGT/reference.newick"

# Viral datasets (multi-FASTA files)
run_one "coronavirus" "$DRIVE_DATA/coronavirus.fasta"
run_one "ebolavirus"  "$DRIVE_DATA/ebolavirus.fasta"
run_one "influenza"   "$DRIVE_DATA/influenza.fasta"
run_one "rhinovirus"  "$DRIVE_DATA/rhinovirus.fasta"

# Mammal mtDNA
run_one "mammal-mtdna" "$DRIVE_DATA/mammal_mtdna.fasta"

# ============================================================
# Post-processing: Evaluate + Generate Figures
# ============================================================

FIGURES_DIR="${PROJECT_DIR}/benchmark/figures"
mkdir -p "$FIGURES_DIR"

# ---- Collect entropy curves ----
echo "[POST-1] Collecting entropy curves..."
ENTROPY_DIR="${RESULTS_DIR}/entropy_curves"
mkdir -p "$ENTROPY_DIR"
for ds_dir in "$RESULTS_DIR"/*/; do
    ds=$(basename "$ds_dir")
    for variant in ml-maws-iqtree ml-maws-raxml ml-maws-nostrand; do
        ENTROPY_FILE="$RESULTS_DIR/$ds/$variant/entropy_results.tsv"
        if [ -f "$ENTROPY_FILE" ]; then
            cp "$ENTROPY_FILE" "$ENTROPY_DIR/${ds}_${variant}_entropy.tsv"
        fi
    done
done

# ---- Evaluate nRF/nQD ----
EVAL_JSON="${RESULTS_DIR}/evaluation_results.json"
echo "[POST-2] Computing nRF and nQD metrics..."
python3 "${SCRIPT_DIR}/evaluate.py" --results-dir "$RESULTS_DIR" --output "$EVAL_JSON" 2>/dev/null || true

# ---- Generate figures ----
echo "[POST-3] Generating figures..."
python3 "${SCRIPT_DIR}/plot_results.py" --results "$EVAL_JSON" --output-dir "$FIGURES_DIR" 2>/dev/null || true
python3 "${SCRIPT_DIR}/plot_results.py" --entropy-dir "$ENTROPY_DIR" --output-dir "$FIGURES_DIR" 2>/dev/null || true
python3 "${SCRIPT_DIR}/plot_results.py" --complexity-dir "$RESULTS_DIR" --output-dir "$FIGURES_DIR" 2>/dev/null || true

# Tree visualizations
for ds_dir in "$RESULTS_DIR"/*/; do
    ds=$(basename "$ds_dir")
    TREE="$RESULTS_DIR/$ds/ml-maws-iqtree/ML_MAWS_tree.newick"
    if [ -f "$TREE" ]; then
        python3 "${SCRIPT_DIR}/plot_results.py" --tree "$TREE" \
            --tree-title "ML-MAWS: $ds" --output-dir "$FIGURES_DIR" 2>/dev/null || true
        mv "$FIGURES_DIR/tree.pdf" "$FIGURES_DIR/tree_${ds}.pdf" 2>/dev/null || true
    fi
done

echo ""
echo "============================================"
echo "  ALL REMAINING DATASETS COMPLETE"
echo "============================================"
echo ""
echo "  Results:  $RESULTS_DIR/"
echo "  Figures:  $FIGURES_DIR/"
echo ""
echo "  Copy to Drive:"
echo "    cp -r $RESULTS_DIR /content/drive/MyDrive/ML-MAWS/benchmark/"
echo "    cp -r $FIGURES_DIR /content/drive/MyDrive/ML-MAWS/benchmark/"
