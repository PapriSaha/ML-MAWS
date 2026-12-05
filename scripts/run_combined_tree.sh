#!/bin/bash
# ============================================================
# run_combined_tree.sh - Generate a single massive tree
#
# Collects all FASTA files from individual datasets into a single
# "combined-all" dataset, runs ML-MAWS on it, and plots it.
# ============================================================

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PROJECT_DIR="${SCRIPT_DIR}/.."
RESULTS_DIR="${PROJECT_DIR}/benchmark/results"

# Allow passing data dir as argument, fallback to Drive or local
DATA_DIR="$1"
if [ -z "$DATA_DIR" ]; then
    if [ -d "/content/drive/MyDrive/ML-MAWS-Data" ]; then
        DATA_DIR="/content/drive/MyDrive/ML-MAWS-Data"
    else
        DATA_DIR="${PROJECT_DIR}/data"
    fi
fi

COMBINED_DIR="${PROJECT_DIR}/data/combined-all"

echo "============================================================"
echo "  Generating Combined Single Tree (All Species)"
echo "============================================================"

# 1. Create combined dataset folder
mkdir -p "$COMBINED_DIR"

# Datasets to include
DATASETS=(
    "ecoli-shigella" "ecoli-shigella-hgt" "fish-mtdna" "yersinia-hgt"
    "simulated-hgt-0" "simulated-hgt-250" "simulated-hgt-500" "simulated-hgt-750" "simulated-hgt-1000"
    "coronavirus" "ebolavirus" "influenza" "mammal-mtdna" "rhinovirus"
)

# 2. Copy all FASTA files from subdirectories into combined folder
echo "[1/4] Collecting all species FASTA files from known datasets..."

for ds in "${DATASETS[@]}"; do
    fasta_dir=""
    case "$ds" in
        ecoli-shigella)       fasta_dir="$DATA_DIR/ecoli-shigella" ;;
        ecoli-shigella-hgt)   fasta_dir="$DATA_DIR/ecoli_shigella(HGT)" ;;
        fish-mtdna)           fasta_dir="$DATA_DIR/fish_mtDNA" ;;
        yersinia-hgt)         fasta_dir="$DATA_DIR/yersinia-HGT" ;;
        simulated-hgt-0)      fasta_dir="$DATA_DIR/simulated-HGT/hgt_0" ;;
        simulated-hgt-250)    fasta_dir="$DATA_DIR/simulated-HGT/hgt_250" ;;
        simulated-hgt-500)    fasta_dir="$DATA_DIR/simulated-HGT/hgt_500" ;;
        simulated-hgt-750)    fasta_dir="$DATA_DIR/simulated-HGT/hgt_750" ;;
        simulated-hgt-1000)   fasta_dir="$DATA_DIR/simulated-HGT/hgt_1000" ;;
        coronavirus)          fasta_dir="$DATA_DIR/coronavirus" ;;
        ebolavirus)           fasta_dir="$DATA_DIR/ebolavirus" ;;
        influenza)            fasta_dir="$DATA_DIR/influenza" ;;
        mammal-mtdna)         fasta_dir="$DATA_DIR/mammal-mtdna" ;;
        rhinovirus)           fasta_dir="$DATA_DIR/rhinovirus" ;;
        *)                    fasta_dir="$DATA_DIR/$ds" ;;
    esac

    # If the folder exists, copy its contents
    if [ -d "$fasta_dir" ]; then
        echo "  -> Copying from $fasta_dir..."
        find "$fasta_dir" -type f \( -name "*.fasta" -o -name "*.fa" -o -name "*.fna" \) -print0 | while IFS= read -r -d $'\0' file; do
            base=$(basename "$file")
            # Copy with prefix so we don't overwrite
            cp "$file" "$COMBINED_DIR/${ds}_${base}"
        done
    else
        echo "  [WARN] Dataset folder not found: $fasta_dir"
    fi
done

NUM_FILES=$(ls -1 "$COMBINED_DIR"/*.fa "$COMBINED_DIR"/*.fasta "$COMBINED_DIR"/*.fna 2>/dev/null | wc -l)
echo "  Found $NUM_FILES unique species sequences."

if [ "$NUM_FILES" -eq 0 ]; then
    echo "ERROR: No FASTA files found. Are your datasets inside $DATA_DIR?"
    exit 1
fi

# 3. Run ML-MAWS pipeline
echo ""
# 3. Run ML-MAWS pipeline
echo ""
echo "[2/4] Running ML-MAWS pipeline on combined dataset..."
# We use IQ-TREE by default, as it's the most robust
bash "$SCRIPT_DIR/ml_maws.sh" -i "$COMBINED_DIR" -o "${RESULTS_DIR}/combined-all/ml-maws-iqtree" -m 15 -t 4 --strand-aware --tree-builder iqtree

# Failsafe: If IQ-TREE crashes on the massive dataset (very common with hundreds of species), 
# we build a Neighbor-Joining tree from the ML-MAWS distance matrix instead.
if [ ! -f "${RESULTS_DIR}/combined-all/ml-maws-iqtree/ML_MAWS_tree.newick" ]; then
    echo "  [WARN] IQ-TREE failed or skipped. Building Neighbor-Joining tree as fallback..."
    python3 "$SCRIPT_DIR/dist_to_nj.py" \
        "${RESULTS_DIR}/combined-all/ml-maws-iqtree/ml_maws_matrix.tsv" \
        "${RESULTS_DIR}/combined-all/ml-maws-iqtree/ML_MAWS_tree.newick" tsv
fi

# 4. Generate Tree Plot
echo ""
echo "[3/4] Generating Tree Plot..."
# Run the plot_trees.py script
python3 "$SCRIPT_DIR/plot_trees.py" --results-dir "$RESULTS_DIR" --output-dir "${PROJECT_DIR}/paper/figures/trees"

echo ""
echo "[4/4] Done!"
echo "Your combined tree is saved at: paper/figures/trees/combined-all_tree.png"
