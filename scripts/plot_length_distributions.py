#!/usr/bin/env python3
"""
Plot distributions of CDR alpha lengths and antigen length from seq_data.csv.
Handles duplicate pdb_id entries by averaging values per pdb_id.
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
from matplotlib.ticker import MaxNLocator


def load_and_process_data(csv_path: str) -> pd.DataFrame:
    df = pd.read_csv(csv_path)
    
    length_cols = ['cdr_a1_length', 'cdr_a2_length', 'cdr_a3_length', 'antigen_length']
    
    df_unique = df.groupby('pdb_id')[length_cols].mean().reset_index()
    
    return df_unique


def plot_length_distributions(df: pd.DataFrame, output_dir: Path):
    """Plot distributions of CDR alpha lengths and antigen length."""
    
    # Color palette inspired by analyze_structural_metrics.ipynb
    palette = ["#2C5F7C", "#69A8C5", "#A7D4E8", "#8B4A6B"]
    
    # Data to plot
    length_cols = {
        'cdr_a1_length': ('CDR α1 Length', palette[0]),
        'cdr_a2_length': ('CDR α2 Length', palette[1]),
        'cdr_a3_length': ('CDR α3 Length', palette[2]),
        'antigen_length': ('Antigen Length', palette[3])
    }
    
    # Set theme
    sns.set_theme(style="whitegrid", font_scale=1.1)
    
    fig, axes = plt.subplots(2, 2, figsize=(12, 6), dpi=150)
    axes = axes.flatten()
    
    for ax, (col, (label, color)) in zip(axes, length_cols.items()):
        data = df[col].dropna()
        
        min_val = int(data.min())
        max_val = int(data.max())
        bins = np.arange(min_val, max_val + 2) - 0.5  # Center bars on integers
        
        ax.hist(
            data,
            bins=bins,
            color=color,
            edgecolor=color,
            alpha=0.7,
            rwidth=1.0
        )
        sns.kdeplot(data=data, color='0.2', linewidth=1.5, ax=ax)
        
        mean_val = data.mean()
        std_val = data.std()
        median_val = data.median()
        
        ax.axvline(mean_val, color='#333333', linestyle='--', linewidth=1.5, label=f'Mean: {mean_val:.1f}')
        ax.axvline(median_val, color='#666666', linestyle=':', linewidth=1.5, label=f'Median: {median_val:.1f}')
        
        ax.set_xlabel('Length (residues)', fontweight='medium', fontsize=11)
        ax.set_ylabel('Count', fontweight='medium', fontsize=11)
        ax.set_title(f'{label} Distribution\n(n={len(data)}, μ={mean_val:.1f}±{std_val:.1f})', 
                     fontweight='bold', fontsize=12, pad=10)
        ax.legend(loc='upper right', fontsize=9, frameon=True, fancybox=False, edgecolor='0.7')
        
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    
    sns.despine(left=False, bottom=False)
    plt.tight_layout()
    
    output_path = output_dir / 'cdr_alpha_antigen_length_distributions.png'
    plt.savefig(output_path, bbox_inches='tight', dpi=300)
    plt.savefig(output_dir / 'cdr_alpha_antigen_length_distributions.pdf', bbox_inches='tight')
    print(f"Saved: {output_path}")
    
    plt.show()
    
    return fig


def plot_combined_cdr_distribution(df: pd.DataFrame, output_dir: Path):
    """Plot all CDR alpha lengths in a single overlaid histogram."""
    
    palette = ["#2C5F7C", "#69A8C5", "#A7D4E8"]
    
    sns.set_theme(style="whitegrid", font_scale=1.1)
    fig, ax = plt.subplots(figsize=(10, 4), dpi=150)
    
    cdr_cols = {
        'cdr_a1_length': ('CDR α1', palette[0]),
        'cdr_a2_length': ('CDR α2', palette[1]),
        'cdr_a3_length': ('CDR α3', palette[2])
    }
    
    all_data = pd.concat([df[col].dropna() for col in cdr_cols.keys()])
    global_min = int(all_data.min())
    global_max = int(all_data.max())
    bins = np.arange(global_min, global_max + 2) - 0.5  # Center bars on integers
    
    for col, (label, color) in cdr_cols.items():
        data = df[col].dropna()
        ax.hist(
            data,
            bins=bins,
            color=color,
            edgecolor=color,
            alpha=0.5,
            rwidth=1.0,
            label=f'{label} (μ={data.mean():.1f}±{data.std():.1f})'
        )
    
    ax.set_xlabel('Length (residues)', fontweight='medium', fontsize=12)
    ax.set_ylabel('Count', fontweight='medium', fontsize=12)
    ax.set_title('CDR α Loop Length Distributions', fontweight='bold', fontsize=14, pad=12)
    ax.legend(title='CDR Loop', frameon=True, fancybox=False, edgecolor='0.7', title_fontsize=10)
    
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    
    sns.despine(left=False, bottom=False)
    plt.tight_layout()
    
    output_path = output_dir / 'cdr_alpha_length_combined.png'
    plt.savefig(output_path, bbox_inches='tight', dpi=300)
    plt.savefig(output_dir / 'cdr_alpha_length_combined.pdf', bbox_inches='tight')
    print(f"Saved: {output_path}")
    
    plt.show()
    
    return fig


def print_summary_stats(df: pd.DataFrame):
    """Print summary statistics for all length columns."""
    print("\n" + "="*60)
    print("Summary Statistics (per unique pdb_id)")
    print("="*60)
    
    length_cols = ['cdr_a1_length', 'cdr_a2_length', 'cdr_a3_length', 'antigen_length']
    
    for col in length_cols:
        data = df[col].dropna()
        print(f"\n{col}:")
        print(f"  n     = {len(data)}")
        print(f"  mean  = {data.mean():.2f}")
        print(f"  std   = {data.std():.2f}")
        print(f"  min   = {data.min():.0f}")
        print(f"  max   = {data.max():.0f}")
        print(f"  median= {data.median():.1f}")


def main():
    script_dir = Path(__file__).parent
    csv_path = script_dir / 'seq_data.csv'
    output_dir = script_dir
    
    print(f"Loading data from: {csv_path}")
    
    df = load_and_process_data(csv_path)
    print(f"Loaded {len(df)} unique PDB IDs")
    
    print_summary_stats(df)
    
    print("\n" + "="*60)
    print("Generating plots...")
    print("="*60)
    
    plot_length_distributions(df, output_dir)
    plot_combined_cdr_distribution(df, output_dir)
    
    print("\nDone!")


if __name__ == '__main__':
    main()
