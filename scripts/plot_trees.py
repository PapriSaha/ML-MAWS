#!/usr/bin/env python3
"""
plot_trees.py — Top-down dendrogram with colored clade columns.
Matches the CD-MAWS reference figure style exactly.

Reads ML_MAWS_tree.newick from each dataset's results folder.
Pure matplotlib — works on Colab Python 3.12 without ETE3.

Usage:
    python3 scripts/plot_trees.py --results-dir benchmark/results
"""

import os, glob, argparse, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from Bio import Phylo

# ── Dataset display names ──────────────────────────────────────
DISPLAY_NAMES = {
    'ecoli-shigella': 'E. coli / Shigella',
    'ecoli-shigella-hgt': 'E. coli / Shigella (HGT)',
    'fish-mtdna': 'Fish mtDNA',
    'yersinia-hgt': 'Yersinia (HGT)',
    'simulated-hgt-0': 'Simulated (HGT=0)',
    'simulated-hgt-250': 'Simulated (HGT=250)',
    'simulated-hgt-500': 'Simulated (HGT=500)',
    'simulated-hgt-750': 'Simulated (HGT=750)',
    'simulated-hgt-1000': 'Simulated (HGT=1000)',
    'mammal-mtdna': 'Mammal mtDNA',
    'rhinovirus': 'Rhinovirus',
    'influenza': 'Influenza',
    'ebolavirus': 'Ebolavirus',
    'coronavirus': 'Coronavirus',
}

# Soft pastel palette for clade backgrounds
CLADE_PALETTE = [
    "#8FBC8F", "#ADD8E6", "#FFD700", "#D3D3D3",
    "#6495ED", "#FF6347", "#808080", "#DDA0DD",
    "#FA8072", "#F4A460", "#98FB98", "#87CEEB",
    "#FFB6C1", "#DEB887", "#B0C4DE", "#FFA07A",
]


def find_tree(ds_dir):
    """Find ML_MAWS_tree.newick, prefer iqtree."""
    for sub in ['ml-maws-iqtree', 'ml-maws-nostrand', 'ml-maws-raxml']:
        p = os.path.join(ds_dir, sub, 'ML_MAWS_tree.newick')
        if os.path.exists(p):
            return p
    return None


def clean_name(name):
    if not name:
        return ""
    for ext in ['.fasta', '.fa', '.fna', '.gz']:
        name = name.replace(ext, '')
    return name.replace('_', ' ')


class TopDownTree:
    """Render a phylogenetic tree as a top-down dendrogram with colored columns."""

    def __init__(self, tree):
        self.tree = tree
        self.leaves = list(tree.get_terminals())
        self.n = len(self.leaves)

        # Assign x-positions to leaves (0..n-1)
        self.x_pos = {}
        for i, leaf in enumerate(self.leaves):
            self.x_pos[leaf] = i
        self._assign_x(tree.root)

        # Assign y-positions (depth from root, inverted so root is at top)
        self.y_pos = {}
        self._assign_y(tree.root, 0)
        max_y = max(self.y_pos.values()) if self.y_pos else 1
        if max_y == 0:
            max_y = 1
        # Invert: root at top, leaves at bottom
        for node in self.y_pos:
            self.y_pos[node] = max_y - self.y_pos[node]

        self.max_depth = max_y

        # Find clade groups for coloring
        self.groups = self._find_groups()

    def _assign_x(self, clade):
        if clade.is_terminal():
            return self.x_pos[clade]
        child_xs = [self._assign_x(c) for c in clade.clades]
        x = np.mean(child_xs)
        self.x_pos[clade] = x
        return x

    def _assign_y(self, clade, current_depth):
        bl = clade.branch_length or 0
        if bl < 0:
            bl = 0
        depth = current_depth + bl
        self.y_pos[clade] = depth
        if not clade.is_terminal():
            for c in clade.clades:
                self._assign_y(c, depth)

    def _find_groups(self):
        """Get top-level clade groups for coloring."""
        groups = []
        def collect(node, depth=0, max_depth=2):
            if depth >= max_depth or node.is_terminal():
                idxs = [self.x_pos[l] for l in node.get_terminals()]
                if idxs:
                    groups.append(sorted(idxs))
                return
            for c in node.clades:
                collect(c, depth + 1, max_depth)
        collect(self.tree.root)
        return groups

    def render(self, title, output_png, output_pdf=None):
        fig_w = max(10, self.n * 0.45)
        fig_h = max(6, 8)

        fig, ax = plt.subplots(figsize=(fig_w, fig_h))

        # ── 1. Colored vertical columns behind each clade group ──
        for i, grp in enumerate(self.groups):
            color = CLADE_PALETTE[i % len(CLADE_PALETTE)]
            x_min = min(grp) - 0.45
            x_max = max(grp) + 0.45
            rect = mpatches.Rectangle(
                (x_min, -0.5), x_max - x_min, self.max_depth + 1.5,
                facecolor=color, alpha=0.35, edgecolor='none', zorder=0)
            ax.add_patch(rect)

        # ── 2. Draw tree branches (top-down) ──
        self._draw(ax, self.tree.root)

        # ── 3. Leaf dots ──
        for leaf in self.leaves:
            x = self.x_pos[leaf]
            y = self.y_pos[leaf]
            ax.plot(x, y, 'o', color='#2d3436', markersize=3, zorder=5)

        # ── 4. Rotated species names below the tree ──
        for leaf in self.leaves:
            x = self.x_pos[leaf]
            name = clean_name(leaf.name)
            ax.text(x, -0.15, name, rotation=90, ha='center', va='top',
                    fontsize=7, fontfamily='sans-serif', zorder=6)

        # ── 5. Clade group labels at the very bottom ──
        name_depth = -0.5  # rough depth for labels
        for i, grp in enumerate(self.groups):
            color = CLADE_PALETTE[i % len(CLADE_PALETTE)]
            cx = np.mean(grp)
            # Colored dot
            ax.plot(cx, name_depth - 2.0, 's', color=color,
                    markersize=6, zorder=5)

        # ── 6. Title and axes ──
        ax.set_title(title, fontsize=14, fontweight='bold', pad=12)
        ax.set_xlim(-1, self.n)
        ax.set_ylim(name_depth - 2.5, self.max_depth * 1.1)
        ax.axis('off')

        plt.tight_layout()
        fig.savefig(output_png, dpi=300, bbox_inches='tight', facecolor='white')
        print(f"    PNG: {output_png}")
        if output_pdf:
            fig.savefig(output_pdf, bbox_inches='tight', facecolor='white')
            print(f"    PDF: {output_pdf}")
        plt.close()

    def _draw(self, ax, clade):
        """Draw branches top-down: vertical from parent, horizontal to children."""
        x = self.x_pos[clade]
        y = self.y_pos[clade]

        if not clade.is_terminal():
            child_xs = []
            for child in clade.clades:
                cx = self.x_pos[child]
                cy = self.y_pos[child]
                child_xs.append(cx)
                # Vertical line down to child's depth
                ax.plot([cx, cx], [y, cy], '-', color='#2d3436', lw=1.5, zorder=3)
                self._draw(ax, child)
            # Horizontal connector at parent depth
            if child_xs:
                ax.plot([min(child_xs), max(child_xs)], [y, y], '-',
                        color='#2d3436', lw=1.5, zorder=3)


# ── Main ─────────────────────────────────────────────────────
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--results-dir', default='benchmark/results')
    parser.add_argument('--output-dir', default='paper/figures/trees')
    args = parser.parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    entries = []
    for ds_dir in sorted(glob.glob(os.path.join(args.results_dir, '*'))):
        if not os.path.isdir(ds_dir):
            continue
        ds = os.path.basename(ds_dir)
        tp = find_tree(ds_dir)
        if tp:
            entries.append((ds, DISPLAY_NAMES.get(ds, ds.replace('-',' ').title()), tp))

    if not entries:
        print("No ML-MAWS trees found.")
        return

    print(f"Found {len(entries)} datasets with trees\n")
    for ds, title, tp in entries:
        print(f"  [{ds}] {title}")
        tree = Phylo.read(tp, "newick")
        for c in tree.find_clades():
            if c.branch_length and c.branch_length < 0:
                c.branch_length = 0
        renderer = TopDownTree(tree)
        renderer.render(
            title,
            os.path.join(args.output_dir, f"{ds}_tree.png"),
            os.path.join(args.output_dir, f"{ds}_tree.pdf"))

    print(f"\nAll trees: {args.output_dir}/")


if __name__ == '__main__':
    main()
