#!/usr/bin/env python3
"""
evaluate.py - Comprehensive evaluation: nRF, nQD, tree comparison

Computes:
  1. Normalized Robinson-Foulds distance (nRF)
  2. Normalized Quartet Distance (nQD) - via tqDist or internal
  3. Bootstrap support analysis

Usage:
    python3 evaluate.py --ref <ref.newick> --est <est.newick> [--output <results.json>]
    python3 evaluate.py --results-dir <dir>  (batch mode: compares all trees in dir)

Requires: dendropy (pip install dendropy)
"""

import sys
import os
import json
import argparse
from collections import defaultdict

def compute_nrf(ref_path, est_path):
    """Compute normalized Robinson-Foulds distance."""
    import dendropy
    from dendropy.calculate import treecompare

    tns = dendropy.TaxonNamespace()

    ref = dendropy.Tree.get(path=ref_path, schema="newick",
                            taxon_namespace=tns, rooting="default-unrooted")
    est = dendropy.Tree.get(path=est_path, schema="newick",
                            taxon_namespace=tns, rooting="default-unrooted")

    rf = treecompare.symmetric_difference(ref, est)
    n = len(tns)
    max_rf = 2 * (n - 3)
    nrf = rf / max_rf if max_rf > 0 else 0.0

    return {
        "taxa": n,
        "rf": rf,
        "max_rf": max_rf,
        "nrf": round(nrf, 6)
    }


def compute_nqd(ref_path, est_path):
    """
    Compute normalized Quartet Distance.
    Uses dendropy's quartet enumeration for small trees,
    or tqDist command-line tool if available.
    """
    # Try tqDist first (much faster for large trees)
    import shutil
    tqdist_bin = shutil.which("quartet_dist")
    if tqdist_bin:
        import subprocess
        result = subprocess.run(
            [tqdist_bin, ref_path, est_path],
            capture_output=True, text=True
        )
        if result.returncode == 0:
            qd = int(result.stdout.strip())
            # Count total quartets: C(n,4)
            import dendropy
            tns = dendropy.TaxonNamespace()
            ref = dendropy.Tree.get(path=ref_path, schema="newick",
                                    taxon_namespace=tns, rooting="default-unrooted")
            n = len(tns)
            from math import comb
            total_quartets = comb(n, 4)
            nqd = qd / total_quartets if total_quartets > 0 else 0.0
            return {"qd": qd, "total_quartets": total_quartets, "nqd": round(nqd, 6)}

    # Fallback: use dendropy (slow for large trees)
    try:
        import dendropy
        from dendropy.calculate import treecompare

        tns = dendropy.TaxonNamespace()
        ref = dendropy.Tree.get(path=ref_path, schema="newick",
                                taxon_namespace=tns, rooting="default-unrooted")
        est = dendropy.Tree.get(path=est_path, schema="newick",
                                taxon_namespace=tns, rooting="default-unrooted")
        n = len(tns)

        if n > 50:
            return {"nqd": -1, "note": "Too many taxa for dendropy quartet; install tqDist"}

        # Enumerate quartets
        from itertools import combinations
        taxa_list = list(tns)
        total = 0
        diff = 0
        for combo in combinations(taxa_list, 4):
            total += 1
            t1 = ref.extract_tree_with_taxa(combo)
            t2 = est.extract_tree_with_taxa(combo)
            if treecompare.symmetric_difference(t1, t2) > 0:
                diff += 1

        nqd = diff / total if total > 0 else 0.0
        return {"qd": diff, "total_quartets": total, "nqd": round(nqd, 6)}
    except Exception as e:
        return {"nqd": -1, "error": str(e)}


def analyze_bootstrap(tree_path):
    """Extract and summarize bootstrap support from a tree."""
    import dendropy

    tree = dendropy.Tree.get(path=tree_path, schema="newick",
                             rooting="default-unrooted")

    supports = []
    for node in tree.internal_nodes():
        if node.label is not None:
            try:
                val = float(node.label)
                supports.append(val)
            except ValueError:
                pass

    if not supports:
        return {"avg_bootstrap": -1, "min_bootstrap": -1, "max_bootstrap": -1,
                "num_supported_nodes": 0}

    return {
        "avg_bootstrap": round(sum(supports) / len(supports), 2),
        "min_bootstrap": min(supports),
        "max_bootstrap": max(supports),
        "num_supported_nodes": len(supports),
        "pct_above_70": round(sum(1 for s in supports if s >= 70) / len(supports) * 100, 1),
        "pct_above_90": round(sum(1 for s in supports if s >= 90) / len(supports) * 100, 1)
    }


def evaluate_pair(ref_path, est_path, compute_quartet=True):
    """Full evaluation of a single tree pair."""
    results = {}

    # nRF
    try:
        results["nrf"] = compute_nrf(ref_path, est_path)
    except Exception as e:
        results["nrf"] = {"error": str(e)}

    # nQD
    if compute_quartet:
        try:
            results["nqd"] = compute_nqd(ref_path, est_path)
        except Exception as e:
            results["nqd"] = {"error": str(e)}

    # Bootstrap
    try:
        results["bootstrap"] = analyze_bootstrap(est_path)
    except Exception as e:
        results["bootstrap"] = {"error": str(e)}

    return results


def batch_evaluate(results_dir):
    """Evaluate all method results in a benchmark directory."""
    all_results = {}

    for dataset_dir in sorted(os.listdir(results_dir)):
        dataset_path = os.path.join(results_dir, dataset_dir)
        if not os.path.isdir(dataset_path):
            continue

        ref_tree = None
        # Look for reference tree
        for candidate in ["reference.newick", "ref.newick", "true_tree.newick"]:
            p = os.path.join(dataset_path, candidate)
            if os.path.exists(p):
                ref_tree = p
                break

        if ref_tree is None:
            print(f"[WARN] No reference tree for {dataset_dir}, skipping.")
            continue

        dataset_results = {}

        # Find all estimated trees (from different methods)
        for method_dir in sorted(os.listdir(dataset_path)):
            method_path = os.path.join(dataset_path, method_dir)
            if not os.path.isdir(method_path):
                continue

            # Look for result tree
            est_tree = None
            for candidate in ["ML_MAWS_tree.newick", "result.newick",
                            "output.newick", "tree.newick"]:
                p = os.path.join(method_path, candidate)
                if os.path.exists(p):
                    est_tree = p
                    break

            # Also check for RAxML output
            if est_tree is None:
                for f in os.listdir(method_path):
                    if f.startswith("RAxML_bestTree"):
                        est_tree = os.path.join(method_path, f)
                        break

            if est_tree is None:
                continue

            print(f"  Evaluating: {dataset_dir}/{method_dir}")
            dataset_results[method_dir] = evaluate_pair(ref_tree, est_tree)

        if dataset_results:
            all_results[dataset_dir] = dataset_results

    return all_results


def main():
    parser = argparse.ArgumentParser(description="ML-MAWS Tree Evaluation")
    parser.add_argument("--ref", help="Reference tree (Newick)")
    parser.add_argument("--est", help="Estimated tree (Newick)")
    parser.add_argument("--results-dir", help="Batch: benchmark results directory")
    parser.add_argument("--output", default="evaluation_results.json",
                       help="Output JSON file")
    parser.add_argument("--no-quartet", action="store_true",
                       help="Skip quartet distance (slow for large trees)")
    args = parser.parse_args()

    if args.ref and args.est:
        # Single pair evaluation
        print(f"\nEvaluating: {args.est} vs. {args.ref}")
        results = evaluate_pair(args.ref, args.est, not args.no_quartet)

        print("\n" + "=" * 50)
        print("  Evaluation Results")
        print("=" * 50)
        if "nrf" in results and "error" not in results["nrf"]:
            r = results["nrf"]
            print(f"  nRF:  {r['nrf']:.6f}  (RF={r['rf']}, maxRF={r['max_rf']}, taxa={r['taxa']})")
        if "nqd" in results and "error" not in results["nqd"] and results["nqd"].get("nqd", -1) >= 0:
            r = results["nqd"]
            print(f"  nQD:  {r['nqd']:.6f}")
        if "bootstrap" in results and results["bootstrap"].get("avg_bootstrap", -1) >= 0:
            b = results["bootstrap"]
            print(f"  Bootstrap avg: {b['avg_bootstrap']}, "
                  f">70%: {b.get('pct_above_70', 'N/A')}%, "
                  f">90%: {b.get('pct_above_90', 'N/A')}%")
        print("=" * 50)

        with open(args.output, "w") as f:
            json.dump(results, f, indent=2)
        print(f"\n  Saved to: {args.output}\n")

    elif args.results_dir:
        # Batch evaluation
        print(f"\nBatch evaluation: {args.results_dir}")
        results = batch_evaluate(args.results_dir)

        with open(args.output, "w") as f:
            json.dump(results, f, indent=2)
        print(f"\nSaved to: {args.output}")

        # Print summary table
        print("\n" + "=" * 70)
        print(f"  {'Dataset':<25} {'Method':<20} {'nRF':<10} {'nQD':<10}")
        print("=" * 70)
        for ds, methods in results.items():
            for method, res in methods.items():
                nrf_val = res.get("nrf", {}).get("nrf", "N/A")
                nqd_val = res.get("nqd", {}).get("nqd", "N/A")
                nrf_str = f"{nrf_val:.4f}" if isinstance(nrf_val, float) else str(nrf_val)
                nqd_str = f"{nqd_val:.4f}" if isinstance(nqd_val, float) and nqd_val >= 0 else str(nqd_val)
                print(f"  {ds:<25} {method:<20} {nrf_str:<10} {nqd_str:<10}")
        print("=" * 70)

    else:
        parser.print_help()


if __name__ == "__main__":
    main()
