#!/usr/bin/env python3
"""
plot_baseline_comparisons.py

Generates 6 publication-ready comparison figures for ML-MAWS:
  Fig 1: Accuracy vs. Time Scatter Plot (Trade-off / Pareto Front)
  Fig 2: Log-Scaled Scalability (Time & Memory vs Species)
  Fig 3: nRF Accuracy Bar Chart Across All Datasets
  Fig 4: MSD (Matching Split Distance) Bar Chart Across Datasets
  Fig 5: Bootstrap Support Bar Chart Across Datasets
  Fig 6: Robustness against Horizontal Gene Transfer (HGT)
"""

import os
import glob
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path

# Setup publication-quality plotting style
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.size': 12,
    'axes.labelsize': 14,
    'axes.titlesize': 16,
    'legend.fontsize': 10,
    'xtick.labelsize': 12,
    'ytick.labelsize': 12,
    'figure.dpi': 300,
    'savefig.dpi': 300,
    'savefig.bbox': 'tight',
})

# Harmonized color palette
METHOD_COLORS = {
    'ML-MAWS-IQT': '#1f77b4',     # Strong Blue (Highlight)
    'ML-MAWS-NoStrand': '#aec7e8', # Light Blue
    'Mash': '#ff7f0e',             # Orange
    'Skmer': '#9467bd',            # Purple
    'andi': '#8c564b',             # Brown
    'Co-phylog': '#2ca02c',        # Green
    'kSNP': '#d62728',             # Red
    'CD-MAWS': '#17becf',          # Cyan
    'FFP': '#7f7f7f',              # Gray
    'Peafowl': '#e377c2',          # Pink
}

def _safe_float(val, invalid=('N/A', 'ERROR', 'nan', 'pre-computed', '')):
    """Convert a value to float, returning NaN if it is not a valid number."""
    s = str(val).strip()
    if s in invalid:
        return np.nan
    try:
        return float(s)
    except ValueError:
        return np.nan


def load_data(results_dir):
    all_data = []
    for tsv_file in glob.glob(f"{results_dir}/*/baselines/results.tsv"):
        ds_name = Path(tsv_file).parent.parent.name

        # Determine number of species from reference tree
        ref_tree = os.path.join(Path(tsv_file).parent.parent, "reference.newick")
        num_species = 0
        if os.path.exists(ref_tree):
            with open(ref_tree, 'r') as f:
                content = f.read().strip()
                if content:
                    num_species = content.count(',') + 1

        # Extract HGT level for simulated datasets
        hgt_level = 0
        if 'simulated-hgt' in ds_name:
            try:
                hgt_level = int(ds_name.split('-')[-1])
            except Exception:
                pass

        # Read the TSV
        df = pd.read_csv(tsv_file, sep='\t')
        for _, row in df.iterrows():
            method = row['Method']

            nrf = _safe_float(row.get('nRF'))
            msd = _safe_float(row.get('MSD'))
            bootstrap = _safe_float(row.get('Bootstrap'))
            time_s = _safe_float(row.get('Time(s)'))
            mem_mb = _safe_float(row.get('Memory(MB)'))

            # Skip rows with no nRF or no time (unusable)
            if np.isnan(nrf) or np.isnan(time_s):
                continue

            all_data.append({
                'Dataset': ds_name,
                'Num_Species': num_species,
                'HGT_Level': hgt_level,
                'Method': method,
                'nRF': nrf,
                'MSD': msd,
                'Bootstrap': bootstrap,
                'Accuracy': 1.0 - nrf,
                'Time_s': time_s,
                'Memory_MB': mem_mb,
            })

    return pd.DataFrame(all_data)


# ------------------------------------------------------------------
# Figure 1: Accuracy vs Time (Pareto Front)
# ------------------------------------------------------------------
def plot_pareto_front(df, outdir):
    plt.figure(figsize=(10, 7))

    avg_df = df.groupby('Method').agg({
        'Accuracy': 'mean',
        'Time_s': 'mean'
    }).reset_index()

    for _, row in avg_df.iterrows():
        method = row['Method']
        color = METHOD_COLORS.get(method, '#333333')
        marker = '*' if 'ML-MAWS' in method else 'o'
        size = 400 if 'ML-MAWS' in method else 150

        plt.scatter(row['Time_s'], row['Accuracy'],
                    label=method, color=color, marker=marker, s=size,
                    edgecolors='black', alpha=0.9, zorder=5)
        plt.text(row['Time_s'] * 1.15, row['Accuracy'], method, fontsize=10,
                 va='center', weight='bold' if 'ML-MAWS' in method else 'normal')

    plt.xscale('log')
    plt.xlabel('Average Running Time (seconds) — Log Scale')
    plt.ylabel('Average Topological Accuracy (1.0 − nRF)')
    plt.title('Performance Trade-off: Accuracy vs. Computational Time')
    plt.grid(True, linestyle='--', alpha=0.6)

    plt.savefig(os.path.join(outdir, 'fig1_tradeoff_accuracy_vs_time.pdf'))
    plt.savefig(os.path.join(outdir, 'fig1_tradeoff_accuracy_vs_time.png'))
    plt.close()


# ------------------------------------------------------------------
# Figure 2: Log-Scaled Scalability (Time & Memory)
# ------------------------------------------------------------------
def plot_log_scalability(df, outdir):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6))
    plot_df = df[df['Num_Species'] > 0].sort_values('Num_Species')

    for method in plot_df['Method'].unique():
        m_df = (plot_df[plot_df['Method'] == method]
                .groupby('Num_Species').mean(numeric_only=True).reset_index())
        if len(m_df) == 0:
            continue
        color = METHOD_COLORS.get(method, '#333333')
        lw = 3.0 if 'ML-MAWS' in method else 1.5
        zo = 10 if 'ML-MAWS' in method else 5

        ax1.plot(m_df['Num_Species'], m_df['Time_s'], marker='o',
                 label=method, color=color, linewidth=lw, zorder=zo)

        m_mem = m_df.dropna(subset=['Memory_MB'])
        if len(m_mem) > 0:
            ax2.plot(m_mem['Num_Species'], m_mem['Memory_MB'], marker='o',
                     label=method, color=color, linewidth=lw, zorder=zo)

    ax1.set_yscale('log')
    ax1.set_xlabel('Number of Species')
    ax1.set_ylabel('Running Time (seconds) — Log Scale')
    ax1.set_title('(a) Computational Time Scalability')
    ax1.grid(True, linestyle='--', alpha=0.6)
    ax1.legend()

    ax2.set_yscale('log')
    ax2.set_xlabel('Number of Species')
    ax2.set_ylabel('Peak Memory (MB) — Log Scale')
    ax2.set_title('(b) Peak Memory Scalability')
    ax2.grid(True, linestyle='--', alpha=0.6)

    plt.tight_layout()
    plt.savefig(os.path.join(outdir, 'fig2_log_scalability.pdf'))
    plt.savefig(os.path.join(outdir, 'fig2_log_scalability.png'))
    plt.close()


# ------------------------------------------------------------------
# Figure 3: nRF Bar Chart
# ------------------------------------------------------------------
def plot_nrf_bar_chart(df, outdir):
    plt.figure(figsize=(15, 6))
    sns.barplot(data=df, x='Dataset', y='nRF', hue='Method',
                palette=METHOD_COLORS, edgecolor='black', linewidth=0.5)
    plt.xticks(rotation=45, ha='right')
    plt.ylabel('Topological Error (nRF) — Lower is Better')
    plt.title('Phylogenetic Tree Error Across Datasets')
    plt.legend(bbox_to_anchor=(1.01, 1), loc='upper left')
    plt.grid(axis='y', linestyle='--', alpha=0.6)
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, 'fig3_nrf_across_datasets.pdf'))
    plt.savefig(os.path.join(outdir, 'fig3_nrf_across_datasets.png'))
    plt.close()


# ------------------------------------------------------------------
# Figure 4: MSD Bar Chart
# ------------------------------------------------------------------
def plot_msd_bar_chart(df, outdir):
    msd_df = df.dropna(subset=['MSD'])
    if len(msd_df) == 0:
        print("  No valid MSD data found. Skipping MSD plot.")
        return

    plt.figure(figsize=(15, 6))
    sns.barplot(data=msd_df, x='Dataset', y='MSD', hue='Method',
                palette=METHOD_COLORS, edgecolor='black', linewidth=0.5)
    plt.xticks(rotation=45, ha='right')
    plt.ylabel('Matching Split Distance (MSD) — Lower is Better')
    plt.title('Matching Split Distance Across Datasets')
    plt.legend(bbox_to_anchor=(1.01, 1), loc='upper left')
    plt.grid(axis='y', linestyle='--', alpha=0.6)
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, 'fig4_msd_across_datasets.pdf'))
    plt.savefig(os.path.join(outdir, 'fig4_msd_across_datasets.png'))
    plt.close()


# ------------------------------------------------------------------
# Figure 5: Bootstrap Support Bar Chart
# ------------------------------------------------------------------
def plot_bootstrap_bar_chart(df, outdir):
    bs_df = df.dropna(subset=['Bootstrap'])
    if len(bs_df) == 0:
        print("  No bootstrap data found. Skipping bootstrap plot.")
        return

    plt.figure(figsize=(15, 6))
    sns.barplot(data=bs_df, x='Dataset', y='Bootstrap', hue='Method',
                palette=METHOD_COLORS, edgecolor='black', linewidth=0.5)
    plt.xticks(rotation=45, ha='right')
    plt.ylabel('Average Bootstrap Support (%) — Higher is Better')
    plt.title('Statistical Confidence: Average Bootstrap Support Across Datasets')
    plt.ylim(0, 105)
    plt.axhline(y=70, color='red', linestyle='--', linewidth=1.0, alpha=0.7, label='70% threshold')
    plt.legend(bbox_to_anchor=(1.01, 1), loc='upper left')
    plt.grid(axis='y', linestyle='--', alpha=0.6)
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, 'fig5_bootstrap_across_datasets.pdf'))
    plt.savefig(os.path.join(outdir, 'fig5_bootstrap_across_datasets.png'))
    plt.close()


# ------------------------------------------------------------------
# Figure 6: HGT Robustness
# ------------------------------------------------------------------
def plot_hgt_robustness(df, outdir):
    hgt_df = df[df['Dataset'].str.contains('simulated-hgt', na=False, case=False)].copy()
    if len(hgt_df) == 0:
        print("  No simulated-HGT datasets found. Skipping HGT robustness plot.")
        return

    plt.figure(figsize=(8, 6))
    for method in hgt_df['Method'].unique():
        m_df = hgt_df[hgt_df['Method'] == method].sort_values('HGT_Level')
        if len(m_df) == 0:
            continue
        color = METHOD_COLORS.get(method, '#333333')
        lw = 3.0 if 'ML-MAWS' in method else 1.5
        zo = 10 if 'ML-MAWS' in method else 5
        plt.plot(m_df['HGT_Level'], m_df['nRF'], marker='o',
                 label=method, color=color, linewidth=lw, zorder=zo)

    plt.xlabel('Amount of Horizontal Gene Transfer (HGT Events)')
    plt.ylabel('Topological Error (nRF) — Lower is Better')
    plt.title('Method Robustness Against Horizontal Gene Transfer')
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, 'fig6_hgt_robustness.pdf'))
    plt.savefig(os.path.join(outdir, 'fig6_hgt_robustness.png'))
    plt.close()


# ------------------------------------------------------------------
# Main
# ------------------------------------------------------------------
if __name__ == "__main__":
    import sys
    results_dir = "benchmark/results"
    outdir = "paper/figures"
    os.makedirs(outdir, exist_ok=True)

    print("=" * 60)
    print("  Generating Baseline Comparison Figures")
    print("=" * 60)
    print("Loading data from TSV files...")
    df = load_data(results_dir)

    if len(df) == 0:
        print("ERROR: No data found! Have you run scripts/run_baselines.sh yet?")
        sys.exit(1)

    print(f"Loaded {len(df)} data points.\n")

    # Quick summary table
    print("  Method summary:")
    for method in sorted(df['Method'].unique()):
        m = df[df['Method'] == method]
        avg_nrf = m['nRF'].mean()
        avg_msd = m['MSD'].mean() if m['MSD'].notna().any() else float('nan')
        avg_bs  = m['Bootstrap'].mean() if m['Bootstrap'].notna().any() else float('nan')
        bs_str  = f"{avg_bs:.1f}%" if not np.isnan(avg_bs) else "N/A"
        msd_str = f"{avg_msd:.4f}" if not np.isnan(avg_msd) else "N/A"
        print(f"    {method:20s}  nRF={avg_nrf:.4f}  MSD={msd_str}  Bootstrap={bs_str}")
    print()

    print("[1/6] Generating Figure 1: Accuracy vs Time (Pareto Front)...")
    plot_pareto_front(df, outdir)

    print("[2/6] Generating Figure 2: Log-Scaled Scalability...")
    plot_log_scalability(df, outdir)

    print("[3/6] Generating Figure 3: nRF Bar Charts...")
    plot_nrf_bar_chart(df, outdir)

    print("[4/6] Generating Figure 4: MSD Bar Charts...")
    plot_msd_bar_chart(df, outdir)

    print("[5/6] Generating Figure 5: Bootstrap Support...")
    plot_bootstrap_bar_chart(df, outdir)

    print("[6/6] Generating Figure 6: HGT Robustness...")
    plot_hgt_robustness(df, outdir)

    print(f"\nAll figures successfully saved to {outdir}/")
