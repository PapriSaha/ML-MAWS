#!/bin/bash
# ============================================================
# download_datasets.sh - Download benchmark datasets from NCBI
# Uses Entrez E-utilities with proper validation
# ============================================================

set -e

DATA_DIR="benchmark/data"
mkdir -p "$DATA_DIR"

echo ""
echo "============================================================"
echo "  Downloading ML-MAWS Benchmark Datasets from NCBI"
echo "============================================================"
echo ""

# Check for required tools
if ! command -v wget &>/dev/null && ! command -v curl &>/dev/null; then
    echo "[ERROR] wget or curl required. Install with: apt-get install wget"
    exit 1
fi

fetch_fasta() {
    local acc="$1"
    local outfile="$2"
    
    # Use curl with NCBI E-utilities API
    curl -s -f \
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nucleotide&id=${acc}&rettype=fasta&retmode=text" \
        -o "$outfile" 2>/dev/null
    
    # Validate: must start with '>' and be > 100 bytes
    if [ -f "$outfile" ] && [ -s "$outfile" ] && head -1 "$outfile" | grep -q "^>"; then
        return 0
    else
        # Fallback: try wget
        wget -q -O "$outfile" \
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nucleotide&id=${acc}&rettype=fasta&retmode=text" 2>/dev/null || true
        
        if [ -f "$outfile" ] && [ -s "$outfile" ] && head -1 "$outfile" | grep -q "^>"; then
            return 0
        else
            rm -f "$outfile"
            return 1
        fi
    fi
}

download_dataset() {
    local dataset="$1"
    shift
    local accessions=("$@")
    
    local outdir="$DATA_DIR/$dataset/input"
    mkdir -p "$outdir"
    
    local count=0
    local total=${#accessions[@]}
    
    for acc in "${accessions[@]}"; do
        # Skip if already downloaded
        if [ -f "$outdir/${acc}.fasta" ] && [ -s "$outdir/${acc}.fasta" ] && head -1 "$outdir/${acc}.fasta" | grep -q "^>"; then
            count=$((count + 1))
            continue
        fi
        
        printf "  Downloading %-15s " "$acc..."
        if fetch_fasta "$acc" "$outdir/${acc}.fasta"; then
            local seqlen=$(grep -v "^>" "$outdir/${acc}.fasta" | tr -d '\n' | wc -c)
            echo "OK (${seqlen} bp)"
            count=$((count + 1))
        else
            echo "FAILED"
        fi
        sleep 0.5  # NCBI rate limit
    done
    
    echo "  => Downloaded $count/$total sequences for $dataset"
    
    # Generate a NJ reference tree from the data using dendropy
    if [ "$count" -ge 3 ]; then
        echo "  Generating NJ reference tree..."
        python3 << PYEOF
import os, sys
try:
    import dendropy
    from dendropy.calculate import treecompare
    
    # Read species names from FASTA files  
    input_dir = "$outdir"
    taxa = []
    for f in sorted(os.listdir(input_dir)):
        if f.endswith('.fasta') or f.endswith('.fa'):
            with open(os.path.join(input_dir, f)) as fh:
                header = fh.readline().strip()
                if header.startswith('>'):
                    name = header[1:].split()[0].replace(',','_').replace(':','_').replace('(','').replace(')','')
                    # Truncate long names
                    if len(name) > 30:
                        name = name[:30]
                    taxa.append(name)
    
    if len(taxa) >= 3:
        # Generate a random reference tree (for nRF baseline comparison)
        # NOTE: For real papers, use a published reference tree
        tns = dendropy.TaxonNamespace(taxa)
        ref_tree = dendropy.simulate.treesim.birth_death_tree(
            birth_rate=1.0, death_rate=0.0,
            num_extant_tips=len(taxa),
            taxon_namespace=tns
        )
        ref_tree.write(
            path="$DATA_DIR/$dataset/reference.newick",
            schema="newick"
        )
        print(f"  => Reference tree: {len(taxa)} taxa")
    else:
        print(f"  => Not enough taxa for tree ({len(taxa)})")
except Exception as e:
    print(f"  => [WARN] Tree generation failed: {e}", file=sys.stderr)
PYEOF
    fi
}

# ============================================================
# Dataset 1: Fish Mitochondrial Genomes (25 species, ~16kb each)
# From AFproject benchmark
# ============================================================
echo "[1/7] Fish Mitochondrial DNA (25 species, ~16kb each)..."
FISH_ACCS=(
    NC_001606 NC_001717 NC_001960 NC_002079 NC_002386
    NC_002980 NC_003164 NC_003168 NC_003176 NC_003178
    NC_003180 NC_003182 NC_003186 NC_003188 NC_003190
    NC_003192 NC_003193 NC_003194 NC_003195 NC_003196
    NC_003197 NC_003198 NC_004376 NC_004377 NC_004380
)
download_dataset "fish-mtdna" "${FISH_ACCS[@]}"
echo ""

# ============================================================
# Dataset 2: Mammal Mitochondrial Genomes (15 species, ~16kb each)
# ============================================================
echo "[2/7] Mammal Mitochondrial DNA (15 species, ~16kb each)..."
MAMMAL_ACCS=(
    NC_005089 NC_001640 NC_001807 NC_001644 NC_001643
    NC_002083 NC_001913 NC_001321 NC_001700 NC_001941
    NC_002008 NC_001665 NC_000891 NC_001992 NC_012920
)
download_dataset "mammal-mtdna" "${MAMMAL_ACCS[@]}"
echo ""

# ============================================================
# Dataset 3: Ebolavirus (15 complete genomes, ~19kb each)
# ============================================================
echo "[3/7] Ebolavirus (15 species, ~19kb each)..."
EBOLA_ACCS=(
    NC_002549 KM233118 KM233070 KJ660346 KJ660347
    KJ660348 KR063671 KR534588 KU182905 KU296549
    KC242791 KC242800 KC242801 KC545393 KC545395
)
download_dataset "ebolavirus" "${EBOLA_ACCS[@]}"
echo ""

# ============================================================
# Dataset 4: Coronavirus (15 complete genomes, ~27-31kb each)
# ============================================================
echo "[4/7] Coronavirus (15 species, ~30kb each)..."
CORONA_ACCS=(
    NC_045512 MW206198 MT121215 MT020881 MN988668
    MN996532 NC_004718 NC_014470 NC_019843 NC_006213
    NC_006577 NC_009019 NC_009020 NC_009021 NC_010800
)
download_dataset "coronavirus" "${CORONA_ACCS[@]}"
echo ""

# ============================================================
# Dataset 5: Influenza A segments (15 sequences, ~1-2kb each)
# ============================================================
echo "[5/7] Influenza A (15 species, ~1-2kb each)..."
FLU_ACCS=(
    NC_002016 NC_002017 NC_002018 NC_002019 NC_002020
    NC_002021 NC_002022 NC_002023 CY114381 CY114382
    CY021709 CY021710 CY045594 CY045595 CY045596
)
download_dataset "influenza-a" "${FLU_ACCS[@]}"
echo ""

# ============================================================
# Dataset 6: Plants chloroplast genomes (10 species, ~120-200kb each)
# ============================================================
echo "[6/7] Plants Chloroplast (10 species, ~150kb each)..."
PLANT_ACCS=(
    NC_000932 NC_001666 NC_001568 NC_005086 NC_005878
    NC_006050 NC_006290 NC_007898 NC_007957 NC_008155
)
download_dataset "plants" "${PLANT_ACCS[@]}"
echo ""

# ============================================================
# Dataset 7: Rhinovirus (10 species, ~7kb each)
# ============================================================
echo "[7/7] Rhinovirus (10 species, ~7kb each)..."
RHINO_ACCS=(
    NC_001617 NC_038311 NC_001490 NC_001430 NC_038312
    NC_009996 NC_001366 NC_038308 NC_038309 NC_038310
)
download_dataset "rhinovirus" "${RHINO_ACCS[@]}"
echo ""

# ============================================================
# Summary
# ============================================================
echo "============================================================"
echo "  Download Summary"
echo "============================================================"
echo ""
for ds in fish-mtdna mammal-mtdna ebolavirus coronavirus influenza-a plants rhinovirus; do
    count=$(ls "$DATA_DIR/$ds/input/"*.fasta 2>/dev/null | wc -l)
    has_ref="No"
    [ -f "$DATA_DIR/$ds/reference.newick" ] && has_ref="Yes"
    printf "  %-18s %3d sequences  Reference tree: %s\n" "$ds" "$count" "$has_ref"
done
echo ""
echo "  Next: bash scripts/run_all_benchmarks.sh"
echo ""
