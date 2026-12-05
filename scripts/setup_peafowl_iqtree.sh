#!/bin/bash
# ============================================================
# setup_peafowl_iqtree.sh — Install prerequisites for running
# Peafowl with IQ-TREE on Google Colab
#
# Run this ONCE before executing run_peafowl_all_datasets.sh
# ============================================================

echo "============================================================"
echo "  Setting up Peafowl + IQ-TREE comparison environment"
echo "============================================================"
echo ""

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PROJECT_DIR="${SCRIPT_DIR}/.."
PEAFOWL_DIR="${PROJECT_DIR}/references/Peafowl-repo/Peafowl/SingleTree"

# 1. Install IQ-TREE (if not already installed)
if ! command -v iqtree2 &>/dev/null; then
    echo "[1/4] Installing IQ-TREE 2..."
    # Try conda first (common on Colab)
    if command -v conda &>/dev/null; then
        conda install -y -c bioconda iqtree
    else
        # Direct download for Linux x86_64
        cd /tmp
        wget -q "https://github.com/iqtree/iqtree2/releases/download/v2.3.6/iqtree-2.3.6-Linux-intel.tar.gz" \
            -O iqtree.tar.gz 2>/dev/null || \
        wget -q "https://github.com/iqtree/iqtree2/releases/download/v2.2.2.7/iqtree-2.2.2.7-Linux.tar.gz" \
            -O iqtree.tar.gz
        tar xzf iqtree.tar.gz
        IQTREE_BIN=$(find . -name "iqtree2" -type f 2>/dev/null | head -1)
        if [ -n "$IQTREE_BIN" ]; then
            sudo cp "$IQTREE_BIN" /usr/local/bin/iqtree2
            sudo chmod +x /usr/local/bin/iqtree2
        fi
        rm -rf iqtree.tar.gz iqtree-*
        cd "$SCRIPT_DIR"
    fi
    
    if command -v iqtree2 &>/dev/null; then
        echo "  ✓ IQ-TREE installed: $(iqtree2 --version 2>&1 | head -1)"
    else
        echo "  ✗ IQ-TREE installation failed."
        echo "    Please install manually from: http://www.iqtree.org/"
        exit 1
    fi
else
    echo "[1/4] IQ-TREE already installed: $(iqtree2 --version 2>&1 | head -1)"
fi

# 2. Install Jellyfish (if not already installed)
if ! command -v jellyfish &>/dev/null; then
    echo "[2/4] Installing Jellyfish..."
    sudo apt-get update -qq && sudo apt-get install -y -qq jellyfish 2>/dev/null || \
    conda install -y -c bioconda jellyfish 2>/dev/null || true
    
    if command -v jellyfish &>/dev/null; then
        echo "  ✓ Jellyfish installed: $(jellyfish --version 2>&1)"
    else
        echo "  ✗ Jellyfish installation failed."
        exit 1
    fi
else
    echo "[2/4] Jellyfish already installed: $(jellyfish --version 2>&1)"
fi

# 3. Compile Peafowl C++ components
echo "[3/4] Compiling Peafowl C++ components..."
cd "$PEAFOWL_DIR"
g++ -std=c++11 -Ofast kmerMerge.cpp -o kmerMerge -lpthread 2>/dev/null && echo "  ✓ kmerMerge compiled" || echo "  ✗ kmerMerge compilation failed"
g++ -Ofast entropy.cpp -o entropy -lpthread 2>/dev/null && echo "  ✓ entropy compiled" || echo "  ✗ entropy compilation failed"
g++ -Ofast findMaxEntropy.cpp -o findMaxEntropy -lpthread 2>/dev/null && echo "  ✓ findMaxEntropy compiled" || echo "  ✗ findMaxEntropy compilation failed"

# Make scripts executable
chmod +x main_script.sh main_script_iqtree.sh differentKmerEntropy.sh final_run.sh transpose.sh
cd "$SCRIPT_DIR"

# 4. Verify the modified Peafowl script exists
echo "[4/4] Checking main_script_iqtree.sh..."
if [ -f "$PEAFOWL_DIR/main_script_iqtree.sh" ]; then
    echo "  ✓ main_script_iqtree.sh found"
else
    echo "  ✗ main_script_iqtree.sh not found!"
    echo "    Expected at: $PEAFOWL_DIR/main_script_iqtree.sh"
    exit 1
fi

# 5. Python dependencies
echo ""
echo "Checking Python dependencies..."
python3 -c "import dendropy; print(f'  ✓ dendropy {dendropy.__version__}')" 2>/dev/null || \
    { echo "  Installing dendropy..."; pip install dendropy -q; }

echo ""
echo "============================================================"
echo "  Setup complete! Ready to run:"
echo ""
echo "    bash scripts/run_peafowl_all_datasets.sh 12"
echo ""
echo "  (Use 12 threads on Google Colab)"
echo "============================================================"
