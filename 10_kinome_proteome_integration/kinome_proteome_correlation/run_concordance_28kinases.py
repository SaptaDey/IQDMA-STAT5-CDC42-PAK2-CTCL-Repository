#!/usr/bin/env python3
"""
Concordance Analysis for 28-Kinase Union Dataset
PXD035699 IQDMA-SeAx Proteomics Project

Uses the pre-computed 28-kinase union dataset (25 Both + 2 QRILC-only + 1 Deconv-only)
to calculate concordance between kinome screen inhibition and proteomics Hedges' g.

Data Source: kinome_28kinase_union.tsv
- Kinome: % Inhibition at 10uM
- Proteomics: Hedges' g effect sizes (QRILC imputation)

Expected result: NEGATIVE correlation
- Higher kinome inhibition -> kinase less active -> downstream effects
- Higher inhibition % should correlate with more negative Hedges' g
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats
from scipy.stats import pearsonr, spearmanr
import warnings
warnings.filterwarnings('ignore')

# Configuration
INPUT_FILE = '/mnt/storage_4t/pxdo35699_SPS_deep_2025/Kinome_Proteomics_Integration/data/processed/kinome_28kinase_union.tsv'
OUTPUT_DIR = '/mnt/storage_4t/pxdo35699_SPS_deep_2025/Kinome_Proteomics_Integration/analysis/02_concordance_stats/'

# Pathway color mapping
PATHWAY_COLORS = {
    'JAK_STAT': '#E53935',      # Red
    'PAK': '#1E88E5',           # Blue
    'MAPK_ERK': '#43A047',      # Green
    'PI3K_AKT_mTOR': '#FB8C00', # Orange
    'RTK': '#8E24AA',           # Purple
    'PIM': '#00ACC1',           # Cyan
    'Cell_Cycle': '#FFB300',    # Amber
    'IKK_NFkB': '#6D4C41',      # Brown
    'PKC': '#EC407A',           # Pink
    'SRC_Family': '#7CB342',    # Light Green
    'Aurora': '#5E35B1',        # Deep Purple
    'Autophagy': '#00897B',     # Teal
    'Rho_GTPase': '#D81B60',    # Pink-Red
    'Other': '#9E9E9E'          # Gray
}

# Effect size thresholds and colors
EFFECT_THRESHOLDS = {
    'Definitive': 3.0,
    'Strong': 1.5,
    'Notable': 0.8,
    'Small': 0.0
}

EFFECT_COLORS = {
    'Definitive': '#8B0000',   # Dark red
    'Strong': '#D62728',       # Red
    'Notable': '#FF7F0E',      # Orange
    'Small': '#1F77B4',        # Blue
    'Not_Detected': '#CCCCCC'  # Gray
}

# Key kinases to annotate
KEY_KINASES = ['PAK2', 'PAK1', 'PAK3', 'ABL1', 'CDK7', 'ROCK2', 'CDC42', 'JAK1', 'BRAF', 'PLK1', 'RAC1']


def load_28kinase_union():
    """Load the 28-kinase union dataset."""
    df = pd.read_csv(INPUT_FILE, sep='\t')
    print(f"Loaded 28-kinase union: {len(df)} total kinases")

    # Filter to detected only
    detected = df[df['Detection_Source'] != 'Not_Detected'].copy()
    print(f"Detected kinases: {len(detected)}")

    # Show detection breakdown
    print("\nDetection source breakdown:")
    print(detected['Detection_Source'].value_counts())

    return df, detected


def calculate_correlations(detected_df):
    """Calculate correlation statistics."""
    # Use Kinome_Inhibition_Pct and Hedges_g columns
    x = detected_df['Kinome_Inhibition_Pct'].values
    y = detected_df['Hedges_g'].values

    # Remove any NaN values
    valid_mask = ~(np.isnan(x) | np.isnan(y))
    x = x[valid_mask]
    y = y[valid_mask]
    n = len(x)

    print(f"\nValid data points for correlation: {n}")

    # Pearson correlation
    pearson_r, pearson_p = pearsonr(x, y)

    # Spearman correlation (rank-based, more robust)
    spearman_r, spearman_p = spearmanr(x, y)

    # Linear regression
    slope, intercept, r_value, p_value, std_err = stats.linregress(x, y)
    r_squared = r_value**2

    stats_dict = {
        'N_kinases': n,
        'Pearson_r': pearson_r,
        'Pearson_p': pearson_p,
        'Spearman_r': spearman_r,
        'Spearman_p': spearman_p,
        'Slope': slope,
        'Intercept': intercept,
        'R_squared': r_squared,
        'Regression_p': p_value,
        'Std_Error': std_err,
        'Mean_Hedges_g': np.mean(y),
        'Median_Hedges_g': np.median(y)
    }

    print("\n" + "=" * 70)
    print("CORRELATION STATISTICS (28-Kinase Union, Hedges' g)")
    print("=" * 70)
    print(f"N kinases: {n}")
    print(f"Mean Hedges' g: {stats_dict['Mean_Hedges_g']:.3f}")
    print(f"Median Hedges' g: {stats_dict['Median_Hedges_g']:.3f}")
    print(f"\nPearson correlation:  r = {pearson_r:.4f}, p = {pearson_p:.4e}")
    print(f"Spearman correlation: rho = {spearman_r:.4f}, p = {spearman_p:.4e}")
    print(f"\nLinear regression:")
    print(f"  Slope = {slope:.4f} (Hedges' g per % inhibition)")
    print(f"  Intercept = {intercept:.4f}")
    print(f"  R-squared = {r_squared:.4f}")

    # Interpretation
    print("\n" + "-" * 40)
    print("INTERPRETATION:")
    if pearson_r < 0:
        print("NEGATIVE correlation (as expected).")
        print("Higher kinome inhibition -> more negative Hedges' g")
        if spearman_p < 0.05:
            print(f"** Spearman correlation is SIGNIFICANT (p = {spearman_p:.4e}) **")
        else:
            print(f"Spearman correlation is NOT significant (p = {spearman_p:.4e})")
    else:
        print("POSITIVE correlation observed (unexpected).")

    return stats_dict


def classify_concordance(row):
    """Classify concordance category for each kinase."""
    inhib = row['Kinome_Inhibition_Pct']
    hedges_g = row['Hedges_g']

    # High inhibition threshold (top quartile)
    high_inhib_thresh = 30

    # Effect size thresholds
    strong_effect = -0.8  # Negative g = downregulation

    if pd.isna(hedges_g):
        return 'Not_Detected'

    if inhib >= high_inhib_thresh and hedges_g <= strong_effect:
        return 'Concordant_High'  # High inhibition, strong downregulation
    elif inhib < high_inhib_thresh and hedges_g > -0.5:
        return 'Concordant_Low'  # Low inhibition, small effect
    else:
        return 'Discordant'  # Mismatch between kinome and proteomics


def create_scatter_plot(detected_df, stats_dict):
    """Create publication-quality scatter plot."""
    fig, ax = plt.subplots(figsize=(12, 9))

    # Get pathway colors
    colors = [PATHWAY_COLORS.get(p, PATHWAY_COLORS['Other']) for p in detected_df['Kinome_Pathway']]

    # Point sizes based on effect size magnitude
    sizes = [max(80, min(300, abs(g) * 50 + 80)) if pd.notna(g) else 80
             for g in detected_df['Hedges_g']]

    # Scatter plot
    x = detected_df['Kinome_Inhibition_Pct']
    y = detected_df['Hedges_g']

    scatter = ax.scatter(x, y, c=colors, s=sizes, alpha=0.7,
                         edgecolors='black', linewidth=0.5)

    # Regression line
    x_range = np.linspace(x.min() - 5, x.max() + 5, 100)
    y_pred = stats_dict['Slope'] * x_range + stats_dict['Intercept']
    ax.plot(x_range, y_pred, 'k--', linewidth=2, label='Linear regression')

    # Effect size threshold lines
    thresholds = [
        (-0.8, 'Notable (|g|=0.8)', '#FF7F0E', '--'),
        (-1.5, 'Strong (|g|=1.5)', '#D62728', '--'),
        (-3.0, 'Definitive (|g|=3.0)', '#8B0000', '--'),
    ]
    for thresh, label, color, style in thresholds:
        ax.axhline(y=thresh, color=color, linestyle=style, linewidth=1.0, alpha=0.6)

    # Zero reference line
    ax.axhline(y=0, color='gray', linestyle='-', linewidth=1.0, alpha=0.8)

    # Annotate key kinases
    for idx, row in detected_df.iterrows():
        if row['Kinase'] in KEY_KINASES:
            offset_x, offset_y = 5, 5
            if row['Hedges_g'] < -3:
                offset_y = 10
            ax.annotate(
                row['Kinase'],
                (row['Kinome_Inhibition_Pct'], row['Hedges_g']),
                xytext=(offset_x, offset_y), textcoords='offset points',
                fontsize=9, fontweight='bold',
                bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.9, edgecolor='gray'),
                arrowprops=dict(arrowstyle='->', color='gray', lw=0.5)
            )

    # Statistics text box
    textstr = "CORRELATION STATISTICS\n"
    textstr += "-" * 30 + "\n"
    textstr += f"N = {stats_dict['N_kinases']} kinases\n"
    textstr += f"Pearson r = {stats_dict['Pearson_r']:.3f} (p = {stats_dict['Pearson_p']:.2e})\n"
    textstr += f"Spearman rho = {stats_dict['Spearman_r']:.3f} (p = {stats_dict['Spearman_p']:.2e})\n"
    textstr += f"R-squared = {stats_dict['R_squared']:.3f}"

    props = dict(boxstyle='round', facecolor='white', alpha=0.95, edgecolor='black')
    ax.text(0.02, 0.98, textstr, transform=ax.transAxes, fontsize=9,
            verticalalignment='top', bbox=props, family='monospace')

    # Detection source note
    detection_note = "28 Kinases: 25 Both + 2 QRILC-only + 1 Deconv-only"
    ax.text(0.98, 0.02, detection_note, transform=ax.transAxes, fontsize=8,
            verticalalignment='bottom', horizontalalignment='right',
            style='italic', color='gray')

    # Labels and title
    ax.set_xlabel('Kinome Inhibition (%)', fontsize=13, fontweight='bold')
    ax.set_ylabel("Proteomics Hedges' g (10 uM vs Vehicle)", fontsize=13, fontweight='bold')
    ax.set_title("Kinome Screen vs Proteomics Concordance\n28-Kinase Union (QRILC + Deconv Detection)",
                 fontsize=14, fontweight='bold')

    # Legend for pathways
    unique_pathways = detected_df['Kinome_Pathway'].unique()
    pathway_handles = []
    for pathway in sorted(unique_pathways):
        color = PATHWAY_COLORS.get(pathway, PATHWAY_COLORS['Other'])
        handle = plt.scatter([], [], c=color, s=100, label=pathway.replace('_', ' '),
                            edgecolors='black', linewidth=0.5)
        pathway_handles.append(handle)

    reg_line = plt.Line2D([0], [0], color='k', linestyle='--', linewidth=2, label='Linear regression')
    pathway_handles.append(reg_line)

    ax.legend(handles=pathway_handles, loc='lower left', fontsize=8, title='Pathway',
              ncol=2, framealpha=0.9)

    # Axis limits
    ax.set_xlim(-5, x.max() + 10)
    y_min = min(y.min() - 1, -5)
    y_max = max(y.max() + 1, 2)
    ax.set_ylim(y_min, y_max)

    plt.tight_layout()

    # Save PNG only
    output_path = OUTPUT_DIR + 'concordance_scatter_28kinases.png'
    plt.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"\nFigure saved: {output_path}")

    plt.close()
    return output_path


def save_results(detected_df, stats_dict):
    """Save results to TSV and summary text files."""
    import os
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    # Add concordance classification
    detected_df = detected_df.copy()
    detected_df['Concordance_Category'] = detected_df.apply(classify_concordance, axis=1)

    # Save TSV
    output_tsv = OUTPUT_DIR + 'concordance_28kinases.tsv'
    cols_to_save = ['Kinase', 'Kinome_Inhibition_Pct', 'Kinome_Pathway', 'Clinical_Status',
                    'Detection_Source', 'Hedges_g', 'logFC', 'FDR', 'Effect_Category',
                    'Concordance_Category']
    detected_df[cols_to_save].to_csv(output_tsv, sep='\t', index=False)
    print(f"\nData saved: {output_tsv}")

    # Save summary
    output_summary = OUTPUT_DIR + 'concordance_summary_28kinases.txt'
    with open(output_summary, 'w') as f:
        f.write("=" * 70 + "\n")
        f.write("KINOME-PROTEOMICS CONCORDANCE ANALYSIS\n")
        f.write("28-Kinase Union Dataset (Hedges' g Effect Sizes)\n")
        f.write("PXD035699 IQDMA-SeAx CTCL Proteomics Project\n")
        f.write("=" * 70 + "\n\n")

        f.write("DATA SOURCE:\n")
        f.write("-" * 40 + "\n")
        f.write(f"  Input: {INPUT_FILE}\n")
        f.write("  Kinome: % Inhibition at 10uM\n")
        f.write("  Proteomics: Hedges' g (QRILC imputation)\n")
        f.write("  Special case: BRAF uses Deconv Hedges' g\n\n")

        f.write("KINASE DETECTION:\n")
        f.write("-" * 40 + "\n")
        f.write(f"  Total kinases in screen: 97\n")
        f.write(f"  Detected in proteomics: {stats_dict['N_kinases']}\n")
        for src in ['Both', 'QRILC_Only', 'Deconv_Only']:
            count = (detected_df['Detection_Source'] == src).sum()
            f.write(f"    {src}: {count}\n")
        f.write(f"  Detection rate: {stats_dict['N_kinases']/97*100:.1f}%\n\n")

        f.write("CORRELATION STATISTICS:\n")
        f.write("-" * 40 + "\n")
        f.write(f"  Pearson r = {stats_dict['Pearson_r']:.4f} (p = {stats_dict['Pearson_p']:.4e})\n")
        f.write(f"  Spearman rho = {stats_dict['Spearman_r']:.4f} (p = {stats_dict['Spearman_p']:.4e})\n")
        if stats_dict['Spearman_p'] < 0.05:
            f.write("  ** Spearman correlation is STATISTICALLY SIGNIFICANT **\n")
        f.write(f"\n  Linear regression:\n")
        f.write(f"    Slope = {stats_dict['Slope']:.4f}\n")
        f.write(f"    Intercept = {stats_dict['Intercept']:.4f}\n")
        f.write(f"    R-squared = {stats_dict['R_squared']:.4f}\n\n")

        f.write("EFFECT SIZE DISTRIBUTION:\n")
        f.write("-" * 40 + "\n")
        for cat in ['Definitive', 'Strong', 'Notable', 'Small']:
            count = (detected_df['Effect_Category'] == cat).sum()
            f.write(f"  {cat}: {count} kinases\n")

        f.write("\nCONCORDANCE CATEGORIES:\n")
        f.write("-" * 40 + "\n")
        for cat in ['Concordant_High', 'Concordant_Low', 'Discordant']:
            count = (detected_df['Concordance_Category'] == cat).sum()
            f.write(f"  {cat}: {count} kinases\n")

        f.write("\nKEY KINASES:\n")
        f.write("-" * 40 + "\n")
        for _, row in detected_df.sort_values('Kinome_Inhibition_Pct', ascending=False).head(10).iterrows():
            g = row['Hedges_g']
            f.write(f"  {row['Kinase']:8s}: {row['Kinome_Inhibition_Pct']:5.1f}%, ")
            f.write(f"g = {g:+7.3f} ({row['Effect_Category']}), {row['Concordance_Category']}\n")

        f.write("\n" + "=" * 70 + "\n")
        f.write("Analysis completed.\n")

    print(f"Summary saved: {output_summary}")

    return output_tsv, output_summary


def main():
    """Main analysis pipeline."""
    print("=" * 70)
    print("CONCORDANCE ANALYSIS: 28-KINASE UNION")
    print("=" * 70)

    # Load data
    full_df, detected_df = load_28kinase_union()

    if len(detected_df) < 3:
        print("\nERROR: Too few kinases for correlation analysis.")
        return

    # Calculate correlations
    stats_dict = calculate_correlations(detected_df)

    # Create visualization
    create_scatter_plot(detected_df, stats_dict)

    # Save results
    save_results(detected_df, stats_dict)

    print("\n" + "=" * 70)
    print("CONCORDANCE ANALYSIS COMPLETE")
    print("=" * 70)

    return detected_df, stats_dict


if __name__ == '__main__':
    main()
