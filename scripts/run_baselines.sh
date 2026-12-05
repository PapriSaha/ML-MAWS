#!/bin/bash
# ============================================================
# run_baselines.sh - Run ALL baseline methods on a dataset
#
# Runs baseline alignment-free methods and computes nRF against
# a reference tree. Uses EXISTING ML-MAWS trees (already computed).
#
# Usage:
#   bash run_baselines.sh -i <input_dir> -o <output_dir> \
#        --ref <reference.newick> [-t threads]
# ============================================================

# NOTE: No set -e — individual baseline failures must not kill the script

# Ensure GNU time is installed for memory tracking
if ! command -v /usr/bin/time &>/dev/null; then
    echo "Attempting to install GNU time for memory tracking..."
    sudo apt-get install -y time 2>/dev/null || apt-get install -y time 2>/dev/null || true
fi

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PROJECT_DIR="${SCRIPT_DIR}/.."
TOOLS_DIR="${PROJECT_DIR}/tools"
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

if [ -z "$INPUT_DIR" ] || [ -z "$OUTPUT_DIR" ]; then
    echo "Usage: $0 -i <input_dir> -o <output_dir> --ref <ref.newick> [-t threads]"
    exit 1
fi

# Convert to absolute paths immediately
INPUT_DIR="$(cd "$INPUT_DIR" && pwd)"
mkdir -p "$OUTPUT_DIR"
OUTPUT_DIR="$(cd "$OUTPUT_DIR" && pwd)"
if [ -n "$REF_TREE" ] && [ -f "$REF_TREE" ]; then
    REF_TREE="$(cd "$(dirname "$REF_TREE")" && pwd)/$(basename "$REF_TREE")"
fi

# Collection of FASTA files safely
shopt -s nullglob
FASTA_FILES=("$INPUT_DIR"/*.fasta "$INPUT_DIR"/*.fa "$INPUT_DIR"/*.fna)
shopt -u nullglob
NUM_SPECIES=${#FASTA_FILES[@]}

if [ "$NUM_SPECIES" -eq 0 ]; then
    echo "ERROR: No FASTA files (.fasta/.fa/.fna) found in $INPUT_DIR"
    echo "  Contents of $INPUT_DIR:"
    ls "$INPUT_DIR/" | head -10
    exit 1
fi

echo ""
echo "============================================================"
echo "  Running ALL Methods (${NUM_SPECIES} species)"
echo "  Input: $INPUT_DIR"
echo "  Output: $OUTPUT_DIR"
echo "  Reference: $REF_TREE"
echo "============================================================"
echo ""

# Results file
RESULTS_TSV="$OUTPUT_DIR/results.tsv"
echo -e "Method\tnRF\tMSD\tBootstrap\tTime(s)\tMemory(MB)\tTree_File" > "$RESULTS_TSV"

# ============================================================
# Helper: compute nRF and MSD between two trees
# ============================================================
compute_metrics() {
    local ref_tree="$1"
    local est_tree="$2"

    if [ -z "$ref_tree" ] || [ ! -f "$ref_tree" ] || [ ! -f "$est_tree" ]; then
        echo "N/A N/A"
        return
    fi

    python3 -c "
import dendropy
from dendropy.calculate import treecompare
import re, math

tns = dendropy.TaxonNamespace()
ref = dendropy.Tree.get(path='$ref_tree', schema='newick', taxon_namespace=tns, rooting='default-unrooted')
est = dendropy.Tree.get(path='$est_tree', schema='newick', taxon_namespace=tns, rooting='default-unrooted')

# --- nRF ---
rf = treecompare.symmetric_difference(ref, est)
n = len(tns)
max_rf = 2 * (n - 3)
nrf = rf / max_rf if max_rf > 0 else 0.0

# --- Matching Split Distance (MSD) ---
# For each bipartition in the estimated tree, find the closest
# bipartition in the reference tree (by symmetric difference of
# the taxon sets on one side). Sum the minimum distances and
# normalise by the number of non-trivial bipartitions.
def get_bipartitions(tree):
    bps = []
    tree.encode_bipartitions()
    for nd in tree:
        if nd.bipartition and not nd.bipartition.is_trivial():
            leafset = nd.bipartition.leafset_taxa(tns)
            bps.append(frozenset(t.label for t in leafset))
    return bps

ref_bps = get_bipartitions(ref)
est_bps = get_bipartitions(est)

if ref_bps and est_bps:
    total_cost = 0
    all_taxa = set(t.label for t in tns)
    for eb in est_bps:
        min_dist = n  # worst case
        for rb in ref_bps:
            # symmetric difference between two bipartition sides
            d1 = len(eb.symmetric_difference(rb))
            # also check complement
            rb_comp = frozenset(all_taxa - rb)
            d2 = len(eb.symmetric_difference(rb_comp))
            min_dist = min(min_dist, d1, d2)
        total_cost += min_dist
    # Normalise by number of est bipartitions * n (max possible per-split cost)
    msd = total_cost / (len(est_bps) * n) if len(est_bps) > 0 else 0.0
else:
    msd = 1.0 if not est_bps else 0.0

print(f'{nrf:.6f} {msd:.6f}')
" 2>/dev/null || echo "ERROR ERROR"
}

# ============================================================
# Helper: extract average bootstrap support from a newick tree
# Bootstrap values appear as internal node labels in IQ-TREE output
# Baselines (NJ trees) do not have bootstrap values -> returns N/A
# ============================================================
compute_bootstrap() {
    local tree_file="$1"

    if [ ! -f "$tree_file" ]; then
        echo "N/A"
        return
    fi

    python3 -c "
import re
with open('$tree_file') as f:
    tree_str = f.read().strip()

# Extract numeric labels on internal nodes (bootstrap values)
# Pattern: )number: or )number, or )number; or )number)
values = re.findall(r'\)(\d+(?:\.\d+)?)(?=[,:;\)])', tree_str)
float_vals = [float(v) for v in values if 0 < float(v) <= 100]

if float_vals:
    avg = sum(float_vals) / len(float_vals)
    print(f'{avg:.1f}')
else:
    print('N/A')
" 2>/dev/null || echo "N/A"
}

# ============================================================
# Helper: record result for a method
# ============================================================
record_result() {
    local method_name="$1"
    local tree_file="$2"
    local elapsed="$3"
    local peak_mem_mb="$4"

    local metrics
    metrics=$(compute_metrics "$REF_TREE" "$tree_file")
    local nrf=$(echo "$metrics" | awk '{print $1}')
    local msd=$(echo "$metrics" | awk '{print $2}')
    [ -z "$nrf" ] && nrf="N/A"
    [ -z "$msd" ] && msd="N/A"

    local bootstrap
    bootstrap=$(compute_bootstrap "$tree_file")

    echo "    Tree: $tree_file"
    echo "    Time: ${elapsed}s, Memory: ${peak_mem_mb} MB, nRF: $nrf, MSD: $msd, Bootstrap: $bootstrap"
    echo -e "${method_name}\t${nrf}\t${msd}\t${bootstrap}\t${elapsed}\t${peak_mem_mb}\t${tree_file}" >> "$RESULTS_TSV"
}

# ============================================================
# 1. ML-MAWS (use EXISTING trees from benchmark results)
# ============================================================
DS_DIR=$(dirname "$OUTPUT_DIR")  # e.g. benchmark/results/ecoli-shigella

get_mlmaws_metrics() {
    local report="$1"
    if [ -f "$report" ]; then
        python3 -c "
import json
try:
    with open('$report') as f:
        d = json.load(f)
        print(f\"{d['totals']['total_time_seconds']:.0f} {d['totals']['peak_memory_mb']:.0f}\")
except:
    print('pre-computed N/A')
" 2>/dev/null || echo "pre-computed N/A"
    else
        echo "pre-computed N/A"
    fi
}

# Check for existing IQ-TREE result
EXISTING_IQTREE="$DS_DIR/ml-maws-iqtree/ML_MAWS_tree.newick"
if [ -f "$EXISTING_IQTREE" ]; then
    echo "  [ML-MAWS-IQT] Using existing tree..."
    read -r TIME_VAL MEM_VAL <<< $(get_mlmaws_metrics "$DS_DIR/ml-maws-iqtree/complexity_report.json")
    record_result "ML-MAWS-IQT" "$EXISTING_IQTREE" "$TIME_VAL" "$MEM_VAL"
else
    echo "  [ML-MAWS-IQT] No existing tree found. Running ML-MAWS (IQ-TREE) now..."
    bash "$SCRIPT_DIR/ml_maws.sh" -i "$INPUT_DIR" -o "$DS_DIR/ml-maws-iqtree" --iqtree -t "$THREADS" >/dev/null 2>&1 || true
    if [ -f "$EXISTING_IQTREE" ]; then
        read -r TIME_VAL MEM_VAL <<< $(get_mlmaws_metrics "$DS_DIR/ml-maws-iqtree/complexity_report.json")
        record_result "ML-MAWS-IQT" "$EXISTING_IQTREE" "$TIME_VAL" "$MEM_VAL"
    else
        echo "  [ML-MAWS-IQT] Failed to generate tree."
        echo -e "ML-MAWS-IQT\tERROR\tN/A\tN/A\tN/A\tN/A" >> "$RESULTS_TSV"
    fi
fi

# Check for existing nostrand result
EXISTING_NOSTRAND="$DS_DIR/ml-maws-nostrand/ML_MAWS_tree.newick"
if [ -f "$EXISTING_NOSTRAND" ]; then
    echo "  [ML-MAWS-NoStrand] Using existing tree..."
    read -r TIME_VAL MEM_VAL <<< $(get_mlmaws_metrics "$DS_DIR/ml-maws-nostrand/complexity_report.json")
    record_result "ML-MAWS-NoStrand" "$EXISTING_NOSTRAND" "$TIME_VAL" "$MEM_VAL"
else
    echo "  [ML-MAWS-NoStrand] No existing tree found. Running ML-MAWS (No Strand) now..."
    bash "$SCRIPT_DIR/ml_maws.sh" -i "$INPUT_DIR" -o "$DS_DIR/ml-maws-nostrand" -t "$THREADS" >/dev/null 2>&1 || true
    if [ -f "$EXISTING_NOSTRAND" ]; then
        read -r TIME_VAL MEM_VAL <<< $(get_mlmaws_metrics "$DS_DIR/ml-maws-nostrand/complexity_report.json")
        record_result "ML-MAWS-NoStrand" "$EXISTING_NOSTRAND" "$TIME_VAL" "$MEM_VAL"
    else
        echo "  [ML-MAWS-NoStrand] Failed to generate tree."
        echo -e "ML-MAWS-NoStrand\tERROR\tN/A\tN/A\tN/A\tN/A" >> "$RESULTS_TSV"
    fi
fi

# Check for existing RAxML result
EXISTING_RAXML="$DS_DIR/ml-maws-raxml/ML_MAWS_tree.newick"
if [ -f "$EXISTING_RAXML" ]; then
    echo "  [ML-MAWS-RAxML] Using existing tree..."
    read -r TIME_VAL MEM_VAL <<< $(get_mlmaws_metrics "$DS_DIR/ml-maws-raxml/complexity_report.json")
    record_result "ML-MAWS-RAxML" "$EXISTING_RAXML" "$TIME_VAL" "$MEM_VAL"
fi

# ============================================================
# 2. Mash + NJ
# ============================================================
if command -v mash &>/dev/null; then
    MASH_OUT="$OUTPUT_DIR/Mash"
    mkdir -p "$MASH_OUT"
    echo "  [Mash] Running..."

    START=$(date +%s)
    if command -v /usr/bin/time &>/dev/null; then
        /usr/bin/time -v mash triangle -p "$THREADS" "${FASTA_FILES[@]}" > "$MASH_OUT/dist_raw.phylip" 2>"$MASH_OUT/time.log"
        MEM_KB=$(grep "Maximum resident set size" "$MASH_OUT/time.log" | grep -o '[0-9]\+' || echo "")
        [ -n "$MEM_KB" ] && PEAK_MEM=$((MEM_KB / 1024)) || PEAK_MEM="N/A"
    else
        mash triangle -p "$THREADS" "${FASTA_FILES[@]}" > "$MASH_OUT/dist_raw.phylip" 2>"$MASH_OUT/stderr.log"
        PEAK_MEM="N/A"
    fi
    # Strip full paths to basenames (remove path and .fasta extension)
    sed -E 's|/[^ ]*/([^/]+)\.fasta|\1|g; s|/[^ ]*/([^/]+)\.fa|\1|g; s|/[^ ]*/([^/]+)\.fna|\1|g' \
        "$MASH_OUT/dist_raw.phylip" > "$MASH_OUT/dist.phylip"
    python3 "$SCRIPT_DIR/dist_to_nj.py" "$MASH_OUT/dist.phylip" "$MASH_OUT/tree.newick" phylip
    END=$(date +%s)
    ELAPSED=$((END - START))

    record_result "Mash" "$MASH_OUT/tree.newick" "$ELAPSED" "$PEAK_MEM"
else
    echo "  [Mash] SKIPPED (not installed)"
fi

# ============================================================
# 3. Skmer + NJ
# ============================================================
if command -v skmer &>/dev/null; then
    SKMER_OUT="$OUTPUT_DIR/Skmer"
    mkdir -p "$SKMER_OUT"
    echo "  [Skmer] Running..."

    START=$(date +%s)
    if command -v /usr/bin/time &>/dev/null; then
        /usr/bin/time -v skmer reference "$INPUT_DIR" -o "$SKMER_OUT" 2>"$SKMER_OUT/time.log" || true
        MEM_KB=$(grep "Maximum resident set size" "$SKMER_OUT/time.log" | grep -o '[0-9]\+' || echo "")
        [ -n "$MEM_KB" ] && PEAK_MEM=$((MEM_KB / 1024)) || PEAK_MEM="N/A"
    else
        skmer reference "$INPUT_DIR" -o "$SKMER_OUT" 2>"$SKMER_OUT/stderr.log" || true
        PEAK_MEM="N/A"
    fi
    # Find the library directory skmer created
    SKMER_LIB=$(find "$SKMER_OUT" -name "CONFIG" -exec dirname {} \; 2>/dev/null | head -1)
    if [ -n "$SKMER_LIB" ]; then
        skmer distance "$SKMER_LIB" -o "$SKMER_OUT/dist.txt" 2>>"$SKMER_OUT/stderr.log" || true
    fi
    if [ -f "$SKMER_OUT/dist.txt" ]; then
        python3 "$SCRIPT_DIR/dist_to_nj.py" "$SKMER_OUT/dist.txt" "$SKMER_OUT/tree.newick" tsv
    fi
    END=$(date +%s)
    ELAPSED=$((END - START))

    record_result "Skmer" "$SKMER_OUT/tree.newick" "$ELAPSED" "$PEAK_MEM"
else
    echo "  [Skmer] SKIPPED (not installed)"
fi

# ============================================================
# 4. andi + NJ
# ============================================================
if command -v andi &>/dev/null; then
    ANDI_OUT="$OUTPUT_DIR/andi"
    mkdir -p "$ANDI_OUT"
    echo "  [andi] Running..."

    START=$(date +%s)
    # andi takes individual FASTA files as arguments (not concatenated)
    if command -v /usr/bin/time &>/dev/null; then
        /usr/bin/time -v andi -j "${FASTA_FILES[@]}" > "$ANDI_OUT/dist.phylip" 2>"$ANDI_OUT/time.log"
        MEM_KB=$(grep "Maximum resident set size" "$ANDI_OUT/time.log" | grep -o '[0-9]\+' || echo "")
        [ -n "$MEM_KB" ] && PEAK_MEM=$((MEM_KB / 1024)) || PEAK_MEM="N/A"
    else
        andi -j "${FASTA_FILES[@]}" > "$ANDI_OUT/dist.phylip" 2>"$ANDI_OUT/stderr.log"
        PEAK_MEM="N/A"
    fi
    # Strip full paths to basenames in the phylip output
    sed -E 's|/[^ ]*/([^/]+)\.fasta|\1|g; s|/[^ ]*/([^/]+)\.fa|\1|g; s|/[^ ]*/([^/]+)\.fna|\1|g' \
        -i "$ANDI_OUT/dist.phylip"
    python3 "$SCRIPT_DIR/dist_to_nj.py" "$ANDI_OUT/dist.phylip" "$ANDI_OUT/tree.newick" phylip
    END=$(date +%s)
    ELAPSED=$((END - START))

    record_result "andi" "$ANDI_OUT/tree.newick" "$ELAPSED" "$PEAK_MEM"
else
    echo "  [andi] SKIPPED (not installed)"
fi

# ============================================================
# 5. CD-MAWS-SA + NJ
# ============================================================
CDMAWS_MAWGEN="${TOOLS_DIR}/cd-maws-sa/cd-maws-sa/maw-gen"
CDMAWS_DIST="${TOOLS_DIR}/cd-maws-sa/cd-maws-sa/dist-calc"
if [ -f "$CDMAWS_MAWGEN" ] && [ -f "$CDMAWS_DIST" ]; then
    CD_OUT="$OUTPUT_DIR/CD-MAWS"
    mkdir -p "$CD_OUT"
    echo "  [CD-MAWS] Running..."

    MULTI_FASTA="$CD_OUT/all.fasta"
    cat "${FASTA_FILES[@]}" > "$MULTI_FASTA"

    START=$(date +%s)
    if command -v /usr/bin/time &>/dev/null; then
        /usr/bin/time -v "$CDMAWS_MAWGEN" "$MULTI_FASTA" "$CD_OUT/maws.txt" 2 12 2>"$CD_OUT/time.log" || true
        MEM_KB=$(grep "Maximum resident set size" "$CD_OUT/time.log" | grep -o '[0-9]\+' || echo "")
        [ -n "$MEM_KB" ] && PEAK_MEM=$((MEM_KB / 1024)) || PEAK_MEM="N/A"
    else
        "$CDMAWS_MAWGEN" "$MULTI_FASTA" "$CD_OUT/maws.txt" 2 12 2>"$CD_OUT/stderr.log" || true
        PEAK_MEM="N/A"
    fi
    "$CDMAWS_DIST" "$CD_OUT/maws.txt" "$CD_OUT/dist.csv" 2>>"$CD_OUT/stderr.log" || true
    if [ -f "$CD_OUT/dist.csv" ]; then
        python3 "$SCRIPT_DIR/dist_to_nj.py" "$CD_OUT/dist.csv" "$CD_OUT/tree.newick" csv
    fi
    END=$(date +%s)
    ELAPSED=$((END - START))

    record_result "CD-MAWS" "$CD_OUT/tree.newick" "$ELAPSED" "$PEAK_MEM"
else
    echo "  [CD-MAWS] SKIPPED (not compiled at $CDMAWS_MAWGEN)"
fi

# ============================================================
# 6. FFP + NJ
# ============================================================
if command -v ffpry &>/dev/null; then
    FFP_OUT="$OUTPUT_DIR/FFP"
    mkdir -p "$FFP_OUT"
    echo "  [FFP] Running..."

    START=$(date +%s)
    if command -v /usr/bin/time &>/dev/null; then
        # FFP uses a pipe, measure the heaviest part or just wrap the whole pipe
        /usr/bin/time -v bash -c "ffpry -l 18 \"${FASTA_FILES[@]}\" | ffpcol | ffprwn | ffpjsd > \"$FFP_OUT/dist.phylip\"" 2>"$FFP_OUT/time.log"
        MEM_KB=$(grep "Maximum resident set size" "$FFP_OUT/time.log" | grep -o '[0-9]\+' || echo "")
        [ -n "$MEM_KB" ] && PEAK_MEM=$((MEM_KB / 1024)) || PEAK_MEM="N/A"
    else
        ffpry -l 18 "${FASTA_FILES[@]}" | ffpcol | ffprwn | ffpjsd > "$FFP_OUT/dist.phylip" 2>"$FFP_OUT/stderr.log"
        PEAK_MEM="N/A"
    fi
    python3 "$SCRIPT_DIR/dist_to_nj.py" "$FFP_OUT/dist.phylip" "$FFP_OUT/tree.newick" phylip
    END=$(date +%s)
    ELAPSED=$((END - START))

    record_result "FFP" "$FFP_OUT/tree.newick" "$ELAPSED" "$PEAK_MEM"
else
    echo "  [FFP] SKIPPED (not installed)"
fi

# ============================================================
# 7. Co-phylog + NJ
# ============================================================
COPHYLOG=""
if command -v co-phylog &>/dev/null; then
    COPHYLOG="co-phylog"
elif [ -f "${TOOLS_DIR}/co-phylog/co-phylog" ]; then
    COPHYLOG="${TOOLS_DIR}/co-phylog/co-phylog"
fi

if [ -n "$COPHYLOG" ]; then
    COPHY_OUT="$OUTPUT_DIR/Co-phylog"
    mkdir -p "$COPHY_OUT"
    echo "  [Co-phylog] Running..."

    MULTI_FASTA="$COPHY_OUT/all.fasta"
    cat "${FASTA_FILES[@]}" > "$MULTI_FASTA"

    START=$(date +%s)
    if command -v /usr/bin/time &>/dev/null; then
        /usr/bin/time -v "$COPHYLOG" "$MULTI_FASTA" > "$COPHY_OUT/dist.phylip" 2>"$COPHY_OUT/time.log" || true
        MEM_KB=$(grep "Maximum resident set size" "$COPHY_OUT/time.log" | grep -o '[0-9]\+' || echo "")
        [ -n "$MEM_KB" ] && PEAK_MEM=$((MEM_KB / 1024)) || PEAK_MEM="N/A"
    else
        "$COPHYLOG" "$MULTI_FASTA" > "$COPHY_OUT/dist.phylip" 2>"$COPHY_OUT/stderr.log" || true
        PEAK_MEM="N/A"
    fi
    if [ -f "$COPHY_OUT/dist.phylip" ]; then
        python3 "$SCRIPT_DIR/dist_to_nj.py" "$COPHY_OUT/dist.phylip" "$COPHY_OUT/tree.newick" phylip
    fi
    END=$(date +%s)
    ELAPSED=$((END - START))

    record_result "Co-phylog" "$COPHY_OUT/tree.newick" "$ELAPSED" "$PEAK_MEM"
else
    echo "  [Co-phylog] SKIPPED (not compiled)"
fi

# ============================================================
# 8. kSNP4 (or kSNP3)
# ============================================================
KSNP_BIN=""
if command -v kSNP4 &>/dev/null; then
    KSNP_BIN="kSNP4"
elif command -v kSNP3 &>/dev/null; then
    KSNP_BIN="kSNP3"
fi

if [ -n "$KSNP_BIN" ]; then
    KSNP_OUT="$OUTPUT_DIR/kSNP"
    mkdir -p "$KSNP_OUT"
    echo "  [kSNP] Running with $KSNP_BIN..."

    # Create genomes.list (tab-separated: path\tname)
    GENOME_LIST="$KSNP_OUT/genomes.list"
    > "$GENOME_LIST"
    for f in "${FASTA_FILES[@]}"; do
        base=$(basename "$f" | sed 's/\.\(fasta\|fa\|fna\)$//')
        echo -e "$(realpath "$f")\t${base}" >> "$GENOME_LIST"
    done

    START=$(date +%s)
    # Determine optimal k
    KCHOOSER="Kchooser4"
    command -v "$KCHOOSER" &>/dev/null || KCHOOSER="Kchooser"
    if command -v "$KCHOOSER" &>/dev/null; then
        "$KCHOOSER" -in "$GENOME_LIST" 2>"$KSNP_OUT/kchooser_stderr.log" || true
        OPT_K=$(grep -oP 'The optimum value of K is \K[0-9]+' Kchooser.report 2>/dev/null || echo "21")
        mv Kchooser.report "$KSNP_OUT/" 2>/dev/null || true
    else
        OPT_K=21
    fi

    if command -v /usr/bin/time &>/dev/null; then
        /usr/bin/time -v "$KSNP_BIN" -in "$GENOME_LIST" -outdir "$KSNP_OUT/results" -k "$OPT_K" \
            -CPU "$THREADS" 2>"$KSNP_OUT/time.log" || true
        MEM_KB=$(grep "Maximum resident set size" "$KSNP_OUT/time.log" | grep -o '[0-9]\+' || echo "")
        [ -n "$MEM_KB" ] && PEAK_MEM=$((MEM_KB / 1024)) || PEAK_MEM="N/A"
    else
        "$KSNP_BIN" -in "$GENOME_LIST" -outdir "$KSNP_OUT/results" -k "$OPT_K" \
            -CPU "$THREADS" 2>"$KSNP_OUT/stderr.log" || true
        PEAK_MEM="N/A"
    fi

    # Find the resulting tree
    KSNP_TREE=""
    for candidate in "$KSNP_OUT/results/tree.ML.tre" "$KSNP_OUT/results/tree.parsimony.tre" \
                     "$KSNP_OUT/results/"*.tre; do
        if [ -f "$candidate" ]; then
            KSNP_TREE="$candidate"
            break
        fi
    done

    END=$(date +%s)
    ELAPSED=$((END - START))

    if [ -n "$KSNP_TREE" ]; then
        cp "$KSNP_TREE" "$KSNP_OUT/tree.newick"
        record_result "kSNP" "$KSNP_OUT/tree.newick" "$ELAPSED" "$PEAK_MEM"
    else
        echo "    [kSNP] No tree produced."
        echo -e "kSNP\tERROR\tN/A\t${ELAPSED}\tN/A\tN/A" >> "$RESULTS_TSV"
    fi
else
    echo "  [kSNP] SKIPPED (not installed)"
fi

# ============================================================
# 9. Peafowl (original — RAxML)
# ============================================================
PEAFOWL_SCRIPT="${TOOLS_DIR}/../references/Peafowl-repo/Peafowl/SingleTree/main_script.sh"
if [ -f "$PEAFOWL_SCRIPT" ] && command -v jellyfish &>/dev/null && command -v raxmlHPC-PTHREADS &>/dev/null; then
    PEAFOWL_OUT="$OUTPUT_DIR/Peafowl"
    mkdir -p "$PEAFOWL_OUT"
    echo "  [Peafowl] Running..."

    # Peafowl needs a directory with FASTA files
    PEAFOWL_IN="$PEAFOWL_OUT/input"
    mkdir -p "$PEAFOWL_IN"
    for f in "${FASTA_FILES[@]}"; do
        cp "$f" "$PEAFOWL_IN/"
    done

    # Run Peafowl
    START=$(date +%s)
    
    # Needs a dummy reference tree to run (it compares internally, but we just want the output tree)
    DUMMY_TREE="$PEAFOWL_OUT/dummy.newick"
    echo "()" > "$DUMMY_TREE"

    # Need to use absolute paths, but they are already absolute due to conversion at start!
    cd "${TOOLS_DIR}/../references/Peafowl-repo/Peafowl/SingleTree" || exit
    # Usage: ./main_script.sh <tree> <threads> <source_folder> <is_reverse_compliment>
    if command -v /usr/bin/time &>/dev/null; then
        /usr/bin/time -v bash main_script.sh "$DUMMY_TREE" "$THREADS" "$PEAFOWL_IN" 1 > "$PEAFOWL_OUT/stdout.log" 2> "$PEAFOWL_OUT/time.log" || true
        MEM_KB=$(grep "Maximum resident set size" "$PEAFOWL_OUT/time.log" | grep -o '[0-9]\+' || echo "")
        [ -n "$MEM_KB" ] && PEAK_MEM=$((MEM_KB / 1024)) || PEAK_MEM="N/A"
    else
        bash main_script.sh "$DUMMY_TREE" "$THREADS" "$PEAFOWL_IN" 1 > "$PEAFOWL_OUT/stdout.log" 2> "$PEAFOWL_OUT/stderr.log" || true
        PEAK_MEM="N/A"
    fi
    cd "$SCRIPT_DIR/.." || exit

    # Output is saved to ${PEAFOWL_IN}_Result/Result_unrooted_tree_Kmer_*.newick
    PEAFOWL_RESULT_DIR="${PEAFOWL_IN}_Result"
    PEAFOWL_TREE=$(find "$PEAFOWL_RESULT_DIR" -name "Result_unrooted_tree_Kmer_*.newick" 2>/dev/null | head -1)

    END=$(date +%s)
    ELAPSED=$((END - START))

    if [ -n "$PEAFOWL_TREE" ] && [ -f "$PEAFOWL_TREE" ]; then
        cp "$PEAFOWL_TREE" "$PEAFOWL_OUT/tree.newick"
        record_result "Peafowl" "$PEAFOWL_OUT/tree.newick" "$ELAPSED" "$PEAK_MEM"
    else
        echo "    [Peafowl] No tree produced."
        echo -e "Peafowl\tERROR\tN/A\t${ELAPSED}\tN/A\tN/A" >> "$RESULTS_TSV"
    fi
    
    # Cleanup heavy temp files
    rm -rf "$PEAFOWL_IN" "$PEAFOWL_RESULT_DIR"
else
    echo "  [Peafowl] SKIPPED (not installed or missing dependencies)"
fi

# ============================================================
# 10. Peafowl + IQ-TREE (fair comparison — same ML tool as ML-MAWS)
#     Addresses Reviewer 2 Comment R2-3
# ============================================================
PEAFOWL_IQT_SCRIPT="${TOOLS_DIR}/../references/Peafowl-repo/Peafowl/SingleTree/main_script_iqtree.sh"
if [ -f "$PEAFOWL_IQT_SCRIPT" ] && command -v jellyfish &>/dev/null && command -v iqtree2 &>/dev/null; then
    PEAFOWL_IQT_OUT="$OUTPUT_DIR/Peafowl-IQTree"
    mkdir -p "$PEAFOWL_IQT_OUT"
    echo "  [Peafowl-IQTree] Running (same ML tool as ML-MAWS)..."

    PEAFOWL_IQT_IN="$PEAFOWL_IQT_OUT/input"
    mkdir -p "$PEAFOWL_IQT_IN"
    for f in "${FASTA_FILES[@]}"; do
        cp "$f" "$PEAFOWL_IQT_IN/"
    done

    START=$(date +%s)
    DUMMY_TREE="$PEAFOWL_IQT_OUT/dummy.newick"
    echo "()" > "$DUMMY_TREE"

    cd "${TOOLS_DIR}/../references/Peafowl-repo/Peafowl/SingleTree" || exit
    # Copy the IQ-TREE script so it can self-delete without affecting the original
    cp main_script_iqtree.sh main_script_iqtree_run.sh
    chmod +x main_script_iqtree_run.sh

    if command -v /usr/bin/time &>/dev/null; then
        /usr/bin/time -v bash main_script_iqtree_run.sh "$DUMMY_TREE" "$THREADS" "$PEAFOWL_IQT_IN" 1 \
            > "$PEAFOWL_IQT_OUT/stdout.log" 2> "$PEAFOWL_IQT_OUT/time.log" || true
        MEM_KB=$(grep "Maximum resident set size" "$PEAFOWL_IQT_OUT/time.log" | grep -o '[0-9]\+' || echo "")
        [ -n "$MEM_KB" ] && PEAK_MEM=$((MEM_KB / 1024)) || PEAK_MEM="N/A"
    else
        bash main_script_iqtree_run.sh "$DUMMY_TREE" "$THREADS" "$PEAFOWL_IQT_IN" 1 \
            > "$PEAFOWL_IQT_OUT/stdout.log" 2> "$PEAFOWL_IQT_OUT/stderr.log" || true
        PEAK_MEM="N/A"
    fi
    cd "$SCRIPT_DIR/.." || exit

    PEAFOWL_IQT_RESULT_DIR="${PEAFOWL_IQT_IN}_Result"
    PEAFOWL_IQT_TREE=$(find "$PEAFOWL_IQT_RESULT_DIR" -name "Result_unrooted_tree_Kmer_*.newick" 2>/dev/null | head -1)

    END=$(date +%s)
    ELAPSED=$((END - START))

    if [ -n "$PEAFOWL_IQT_TREE" ] && [ -f "$PEAFOWL_IQT_TREE" ]; then
        cp "$PEAFOWL_IQT_TREE" "$PEAFOWL_IQT_OUT/tree.newick"
        record_result "Peafowl-IQTree" "$PEAFOWL_IQT_OUT/tree.newick" "$ELAPSED" "$PEAK_MEM"
    else
        echo "    [Peafowl-IQTree] No tree produced."
        echo -e "Peafowl-IQTree\tERROR\tN/A\t${ELAPSED}\tN/A\tN/A" >> "$RESULTS_TSV"
    fi

    rm -rf "$PEAFOWL_IQT_IN" "$PEAFOWL_IQT_RESULT_DIR" "$DUMMY_TREE"
else
    if ! command -v iqtree2 &>/dev/null; then
        echo "  [Peafowl-IQTree] SKIPPED (iqtree2 not installed)"
    else
        echo "  [Peafowl-IQTree] SKIPPED (missing dependencies)"
    fi
fi

# ============================================================
# Print Summary Table
# ============================================================
echo ""
echo "============================================================"
echo "  nRF Comparison Results"
echo "============================================================"
echo ""
column -t -s $'\t' "$RESULTS_TSV"
echo ""
echo "Results saved to: $RESULTS_TSV"
echo ""
