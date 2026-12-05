#!/usr/bin/env python3
"""
compare_trees.py - Compute nRF and nQD between reference and estimated trees.

Usage:
    python3 compare_trees.py <reference_tree.newick> <estimated_tree.newick>

Requires: dendropy (pip install dendropy)
"""

import sys
import os

def main():
    if len(sys.argv) < 3:
        print("Usage: python3 compare_trees.py <reference.newick> <estimated.newick>")
        sys.exit(1)

    ref_file = sys.argv[1]
    est_file = sys.argv[2]

    if not os.path.exists(ref_file):
        print(f"Error: Reference tree not found: {ref_file}")
        sys.exit(1)
    if not os.path.exists(est_file):
        print(f"Error: Estimated tree not found: {est_file}")
        sys.exit(1)

    try:
        import dendropy
        from dendropy.calculate import treecompare
    except ImportError:
        print("Error: dendropy is required. Install with: pip install dendropy")
        sys.exit(1)

    # Read trees
    tns = dendropy.TaxonNamespace()

    ref_tree = dendropy.Tree.get(
        path=ref_file, schema="newick", taxon_namespace=tns,
        rooting="default-unrooted"
    )
    est_tree = dendropy.Tree.get(
        path=est_file, schema="newick", taxon_namespace=tns,
        rooting="default-unrooted"
    )

    # Compute Robinson-Foulds distance
    rf = treecompare.symmetric_difference(ref_tree, est_tree)

    # Maximum possible RF distance for unrooted binary trees with n taxa
    n = len(tns)
    max_rf = 2 * (n - 3)  # for unrooted binary trees

    if max_rf > 0:
        nrf = rf / max_rf
    else:
        nrf = 0.0

    # Compute weighted RF if branch lengths available
    try:
        wrf = treecompare.weighted_robinson_foulds_distance(ref_tree, est_tree)
    except Exception:
        wrf = -1.0

    # Print results
    print("")
    print("=" * 50)
    print("  Tree Comparison Results")
    print("=" * 50)
    print(f"  Reference:   {ref_file}")
    print(f"  Estimated:   {est_file}")
    print(f"  Taxa:        {n}")
    print(f"  RF distance: {rf}")
    print(f"  Max RF:      {max_rf}")
    print(f"  nRF:         {nrf:.6f}")
    if wrf >= 0:
        print(f"  Weighted RF: {wrf:.6f}")
    print("=" * 50)
    print("")

    # Also write to file next to estimated tree
    out_file = est_file.replace(".newick", "_comparison.txt")
    with open(out_file, "w") as f:
        f.write(f"reference={ref_file}\n")
        f.write(f"estimated={est_file}\n")
        f.write(f"taxa={n}\n")
        f.write(f"rf={rf}\n")
        f.write(f"max_rf={max_rf}\n")
        f.write(f"nrf={nrf:.6f}\n")
        if wrf >= 0:
            f.write(f"wrf={wrf:.6f}\n")

    print(f"  Results saved to: {out_file}")


if __name__ == "__main__":
    main()
