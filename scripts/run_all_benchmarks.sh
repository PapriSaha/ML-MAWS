#!/bin/bash
# ============================================================
# run_all_benchmarks.sh — Run baselines on ALL datasets
#
# Handles the path mapping between results dirs and FASTA data dirs.
# Data source: ML-MAWS-Data/ on Google Drive
#
# Usage on Colab:
#   bash scripts/run_all_benchmarks.sh
# ============================================================

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PROJECT_DIR="${SCRIPT_DIR}/.."

# Google Drive data path (adjust if needed)
DRIVE_DATA="/content/drive/MyDrive/ML-MAWS-Data"
RESULTS_DIR="${PROJECT_DIR}/benchmark/results"

echo "============================================================"
echo "  ML-MAWS Full Benchmark Suite"
echo "============================================================"
echo "  Data: $DRIVE_DATA"
echo "  Results: $RESULTS_DIR"
echo ""

# ============================================================
# Path mapping: results_dir_name → FASTA data path
# ============================================================
resolve_fasta_dir() {
    local ds_name="$1"
    local fasta_dir=""

    case "$ds_name" in
        ecoli-shigella)       fasta_dir="$DRIVE_DATA/ecoli-shigella" ;;
        ecoli-shigella-hgt)   fasta_dir="$DRIVE_DATA/ecoli_shigella(HGT)" ;;
        fish-mtdna)           fasta_dir="$DRIVE_DATA/fish_mtDNA" ;;
        yersinia-hgt)         fasta_dir="$DRIVE_DATA/yersinia-HGT" ;;
        simulated-hgt-0)      fasta_dir="$DRIVE_DATA/simulated-HGT/hgt_0" ;;
        simulated-hgt-250)    fasta_dir="$DRIVE_DATA/simulated-HGT/hgt_250" ;;
        simulated-hgt-500)    fasta_dir="$DRIVE_DATA/simulated-HGT/hgt_500" ;;
        simulated-hgt-750)    fasta_dir="$DRIVE_DATA/simulated-HGT/hgt_750" ;;
        simulated-hgt-1000)   fasta_dir="$DRIVE_DATA/simulated-HGT/hgt_1000" ;;
        # Viral datasets — single files need to be split first
        coronavirus)          fasta_dir="$DRIVE_DATA/coronavirus" ;;
        ebolavirus)           fasta_dir="$DRIVE_DATA/ebolavirus" ;;
        influenza)            fasta_dir="$DRIVE_DATA/influenza" ;;
        mammal-mtdna)         fasta_dir="$DRIVE_DATA/mammal-mtdna" ;;
        rhinovirus)           fasta_dir="$DRIVE_DATA/rhinovirus" ;;
        *)                    fasta_dir="$DRIVE_DATA/$ds_name" ;;
    esac

    # Check if it's a single .fasta file that needs splitting
    if [ -f "${fasta_dir}.fasta" ] && [ ! -d "$fasta_dir" ]; then
        echo "    Splitting ${fasta_dir}.fasta into individual files..."
        mkdir -p "$fasta_dir"
        awk -v outdir="$fasta_dir" '
        /^>/ {
            name = substr($1, 2)
            gsub(/[^a-zA-Z0-9_.-]/, "_", name)
            file = outdir "/" name ".fasta"
        }
        { print >> file }
        ' "${fasta_dir}.fasta"
        echo "    Split into $(ls "$fasta_dir"/*.fasta 2>/dev/null | wc -l) files"
    fi

    echo "$fasta_dir"
}

# ============================================================
# Run baselines on each dataset
# ============================================================
for ds_dir in "$RESULTS_DIR"/*/; do
    ds_name=$(basename "$ds_dir")

    # Skip non-dataset directories
    [ "$ds_name" = "entropy_curves" ] && continue

    # Skip if baselines already done
    if [ -f "${ds_dir}baselines/results.tsv" ]; then
        echo "SKIP: $ds_name (baselines already done)"
        continue
    fi

    # Resolve FASTA input path
    INPUT=$(resolve_fasta_dir "$ds_name")
    if [ ! -d "$INPUT" ]; then
        echo "SKIP: $ds_name (FASTA dir not found: $INPUT)"
        continue
    fi

    # Check if it has any FASTA files
    shopt -s nullglob
    FASTA_COUNT=$(ls "$INPUT"/*.fasta "$INPUT"/*.fa "$INPUT"/*.fna 2>/dev/null | wc -l)
    shopt -u nullglob
    if [ "$FASTA_COUNT" -eq 0 ]; then
        echo "SKIP: $ds_name (no FASTA files in $INPUT)"
        continue
    fi

    # Reference tree
    REF="${ds_dir}reference.newick"
    REF_FLAG=""
    [ -f "$REF" ] && REF_FLAG="--ref $REF"

    echo "========================================="
    echo "  Running baselines: $ds_name ($FASTA_COUNT species)"
    echo "  Input: $INPUT"
    echo "========================================="
    bash "$SCRIPT_DIR/run_baselines.sh" -i "$INPUT" -o "${ds_dir}baselines" $REF_FLAG -t 4
    echo ""
done

echo "============================================================"
echo "  All baselines complete."
echo "============================================================"
