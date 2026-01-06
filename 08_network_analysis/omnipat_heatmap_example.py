#!/usr/bin/env python3
"""
Enhanced Pathway Activity Heatmap for TMT Proteomics
Optimized for IQDMA/CTCL analysis with MAPK/PI3K/AKT focus
"""

import decoupler as dc
import omnipath as op
import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
from scipy import stats
from adjustText import adjust_text

#=============================================================================
# 1. DATA LOADING & VALIDATION
#=============================================================================

def load_and_validate_proteomics(filepath: str) -> pd.DataFrame:
    """
    Load TMT proteomics data with validation checks.
    Expected format: rows=proteins (gene symbols), columns=samples
    """
    mat = pd.read_csv(filepath, index_col=0)
    
    # Validation checks
    print(f"Loaded matrix: {mat.shape[0]} proteins × {mat.shape[1]} samples")
    print(f"Missing values: {mat.isna().sum().sum()}")
    print(f"Index type: {type(mat.index[0])}")
    
    # Check if index looks like gene symbols (not UniProt IDs)
    sample_ids = mat.index[:5].tolist()
    print(f"Sample protein IDs: {sample_ids}")
    
    # Remove rows with all NaN
    mat = mat.dropna(how='all')
    
    # Log2 transform if data appears to be in linear scale
    if mat.median().median() > 100:
        print("⚠️  Data appears linear-scale. Consider log2 transformation.")
        # mat = np.log2(mat + 1)  # Uncomment if needed
    
    return mat

# Load data
mat = load_and_validate_proteomics("TMT_normalized_data.csv")

#=============================================================================
# 2. SAMPLE METADATA (Critical for proper visualization)
#=============================================================================

# Define your experimental design
# Adjust this to match your actual sample names
sample_metadata = pd.DataFrame({
    'sample': mat.columns,
    'treatment': ['Control']*3 + ['IQDMA']*3,  # Adjust to your design
    'replicate': [1, 2, 3, 1, 2, 3]
})
sample_metadata = sample_metadata.set_index('sample')

# Define color palettes for annotations
treatment_colors = {'Control': '#2ecc71', 'IQDMA': '#e74c3c'}
treatment_lut = sample_metadata['treatment'].map(treatment_colors)

#=============================================================================
# 3. RETRIEVE PRIOR KNOWLEDGE NETWORKS
#=============================================================================

# PROGENy: Pathway signatures (14 canonical pathways)
# top=100 gives good balance of coverage vs specificity
progeny = dc.get_progeny(organism='human', top=100)

print(f"\nPROGENy pathways: {progeny['source'].nunique()}")
print(progeny['source'].unique())

# Check overlap between your proteins and PROGENy targets
progeny_targets = set(progeny['target'].unique())
your_proteins = set(mat.index)
overlap = your_proteins & progeny_targets
coverage = len(overlap) / len(progeny_targets) * 100
print(f"\nPROGENy target coverage: {len(overlap)}/{len(progeny_targets)} ({coverage:.1f}%)")

if coverage < 30:
    print("⚠️  Low coverage! Consider using top=500 for broader gene set")
    progeny = dc.get_progeny(organism='human', top=500)

#=============================================================================
# 4. RUN ACTIVITY INFERENCE - CONSENSUS APPROACH
#=============================================================================

# Method 1: Multivariate Linear Model (recommended for pathway activity)
mlm_acts, mlm_pvals = dc.run_mlm(
    mat=mat,
    net=progeny,
    source='source',
    target='target',
    weight='weight',
    verbose=True
)

# Method 2: Univariate Linear Model (more robust to noise)
ulm_acts, ulm_pvals = dc.run_ulm(
    mat=mat,
    net=progeny,
    source='source',
    target='target',
    weight='weight',
    verbose=True
)

# Method 3: Weighted Sum (simple but effective)
wsum_acts, wsum_pvals = dc.run_wsum(
    mat=mat,
    net=progeny,
    source='source',
    target='target',
    weight='weight',
    verbose=True
)

# CONSENSUS: Average z-scores across methods (most robust)
consensus_acts = dc.run_consensus(
    mat=mat,
    net=progeny,
    source='source',
    target='target',
    weight='weight',
    verbose=True
)

# Use consensus estimate
pathway_acts = consensus_acts[['source', 'condition', 'consensus_estimate']].pivot(
    index='source', 
    columns='condition', 
    values='consensus_estimate'
)

#=============================================================================
# 5. STATISTICAL TESTING (Treatment vs Control)
#=============================================================================

def calculate_pathway_statistics(acts_df: pd.DataFrame, 
                                  metadata: pd.DataFrame,
                                  group_col: str = 'treatment',
                                  control: str = 'Control',
                                  treatment: str = 'IQDMA') -> pd.DataFrame:
    """
    Calculate differential pathway activity with statistics.
    """
    results = []
    
    control_samples = metadata[metadata[group_col] == control].index
    treatment_samples = metadata[metadata[group_col] == treatment].index
    
    for pathway in acts_df.index:
        ctrl_vals = acts_df.loc[pathway, control_samples].values
        treat_vals = acts_df.loc[pathway, treatment_samples].values
        
        # t-test
        t_stat, p_val = stats.ttest_ind(treat_vals, ctrl_vals)
        
        # Effect size (Cohen's d)
        pooled_std = np.sqrt((np.std(ctrl_vals)**2 + np.std(treat_vals)**2) / 2)
        cohens_d = (np.mean(treat_vals) - np.mean(ctrl_vals)) / pooled_std if pooled_std > 0 else 0
        
        results.append({
            'pathway': pathway,
            'mean_control': np.mean(ctrl_vals),
            'mean_treatment': np.mean(treat_vals),
            'log2FC': np.mean(treat_vals) - np.mean(ctrl_vals),  # Already in activity space
            't_statistic': t_stat,
            'p_value': p_val,
            'cohens_d': cohens_d
        })
    
    results_df = pd.DataFrame(results)
    
    # Multiple testing correction (Benjamini-Hochberg)
    results_df['p_adjusted'] = stats.false_discovery_control(results_df['p_value'])
    results_df['significant'] = results_df['p_adjusted'] < 0.05
    
    return results_df.sort_values('p_adjusted')

pathway_stats = calculate_pathway_statistics(pathway_acts, sample_metadata)
print("\n=== Pathway Activity Statistics ===")
print(pathway_stats[['pathway', 'log2FC', 'p_value', 'p_adjusted', 'significant']])

#=============================================================================
# 6. PUBLICATION-QUALITY HEATMAP
#=============================================================================

def plot_pathway_heatmap(acts: pd.DataFrame,
                         metadata: pd.DataFrame,
                         stats_df: pd.DataFrame,
                         figsize: tuple = (10, 8),
                         title: str = "Pathway Activity Heatmap") -> plt.Figure:
    """
    Generate publication-quality heatmap with annotations.
    """
    # Order pathways by significance
    pathway_order = stats_df.sort_values('p_adjusted')['pathway'].tolist()
    acts_ordered = acts.loc[pathway_order]
    
    # Order samples by treatment group
    sample_order = metadata.sort_values('treatment').index
    acts_ordered = acts_ordered[sample_order]
    
    # Create figure with annotations
    fig = plt.figure(figsize=figsize)
    
    # Create row colors for significance
    row_colors = stats_df.set_index('pathway').loc[pathway_order, 'significant'].map(
        {True: '#e74c3c', False: '#95a5a6'}
    )
    
    # Create column colors for treatment
    col_colors = metadata.loc[sample_order, 'treatment'].map(treatment_colors)
    
    # Clustermap with annotations
    g = sns.clustermap(
        acts_ordered,
        cmap='RdBu_r',
        center=0,
        vmin=-3, vmax=3,  # Standardized activity scores
        row_cluster=False,  # Keep significance ordering
        col_cluster=False,  # Keep treatment ordering
        row_colors=row_colors,
        col_colors=col_colors,
        figsize=figsize,
        dendrogram_ratio=0.1,
        cbar_pos=(0.02, 0.8, 0.03, 0.15),
        linewidths=0.5,
        linecolor='white'
    )
    
    # Add significance markers
    for i, pathway in enumerate(pathway_order):
        p_adj = stats_df[stats_df['pathway'] == pathway]['p_adjusted'].values[0]
        if p_adj < 0.001:
            marker = '***'
        elif p_adj < 0.01:
            marker = '**'
        elif p_adj < 0.05:
            marker = '*'
        else:
            marker = ''
        
        if marker:
            g.ax_heatmap.text(
                acts_ordered.shape[1] + 0.3, i + 0.5, marker,
                ha='left', va='center', fontsize=10, fontweight='bold'
            )
    
    g.ax_heatmap.set_xlabel('Samples', fontsize=12)
    g.ax_heatmap.set_ylabel('Pathways', fontsize=12)
    g.fig.suptitle(title, fontsize=14, fontweight='bold', y=1.02)
    
    # Add legend for treatment
    from matplotlib.patches import Patch
    legend_elements = [
        Patch(facecolor=treatment_colors['Control'], label='Control'),
        Patch(facecolor=treatment_colors['IQDMA'], label='IQDMA'),
        Patch(facecolor='#e74c3c', label='Significant (adj.p<0.05)'),
        Patch(facecolor='#95a5a6', label='Not significant')
    ]
    g.ax_heatmap.legend(
        handles=legend_elements, 
        loc='upper left', 
        bbox_to_anchor=(1.15, 1),
        frameon=False
    )
    
    plt.tight_layout()
    return g

# Generate heatmap
heatmap_fig = plot_pathway_heatmap(
    pathway_acts, 
    sample_metadata, 
    pathway_stats,
    title="IQDMA Treatment: Pathway Activity in CTCL Cells"
)
plt.savefig("pathway_activity_heatmap.pdf", dpi=300, bbox_inches='tight')
plt.savefig("pathway_activity_heatmap.png", dpi=300, bbox_inches='tight')
plt.show()

#=============================================================================
# 7. INFLAMMATION-FOCUSED ANALYSIS
#=============================================================================

# Define pathway categories for CTCL context
inflammation_pathways = {
    'Pro-inflammatory': ['NFkB', 'TNFa', 'JAK-STAT'],
    'Anti-inflammatory/Suppressive': ['TGFb'],
    'Proliferation/Survival': ['MAPK', 'PI3K', 'EGFR'],
    'Hypoxia/Stress': ['Hypoxia', 'p53', 'Trail'],
    'Other': ['Androgen', 'Estrogen', 'WNT', 'VEGF']
}

def plot_inflammation_summary(stats_df: pd.DataFrame,
                               pathway_categories: dict) -> plt.Figure:
    """
    Summarize pro vs anti-inflammatory pathway changes.
    """
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    
    # Panel A: Bar plot of pathway changes
    ax1 = axes[0]
    
    # Color by category
    category_colors = {
        'Pro-inflammatory': '#e74c3c',
        'Anti-inflammatory/Suppressive': '#3498db',
        'Proliferation/Survival': '#f39c12',
        'Hypoxia/Stress': '#9b59b6',
        'Other': '#95a5a6'
    }
    
    # Map pathways to categories
    pathway_to_cat = {}
    for cat, pathways in pathway_categories.items():
        for p in pathways:
            pathway_to_cat[p] = cat
    
    stats_df['category'] = stats_df['pathway'].map(pathway_to_cat)
    stats_df['color'] = stats_df['category'].map(category_colors)
    
    # Sort by log2FC
    plot_df = stats_df.sort_values('log2FC', ascending=True)
    
    bars = ax1.barh(
        plot_df['pathway'], 
        plot_df['log2FC'],
        color=plot_df['color'],
        edgecolor='black',
        linewidth=0.5
    )
    
    # Add significance markers
    for i, (idx, row) in enumerate(plot_df.iterrows()):
        if row['p_adjusted'] < 0.05:
            marker = '*' if row['p_adjusted'] >= 0.01 else '**' if row['p_adjusted'] >= 0.001 else '***'
            x_pos = row['log2FC'] + 0.1 if row['log2FC'] > 0 else row['log2FC'] - 0.15
            ax1.text(x_pos, i, marker, va='center', fontweight='bold')
    
    ax1.axvline(0, color='black', linestyle='-', linewidth=0.8)
    ax1.set_xlabel('Activity Change (IQDMA vs Control)', fontsize=11)
    ax1.set_title('A) Pathway Activity Changes', fontsize=12, fontweight='bold')
    ax1.spines['top'].set_visible(False)
    ax1.spines['right'].set_visible(False)
    
    # Panel B: Summary by category
    ax2 = axes[1]
    
    category_summary = stats_df.groupby('category').agg({
        'log2FC': 'mean',
        'significant': 'sum'
    }).reset_index()
    
    ax2.bar(
        category_summary['category'],
        category_summary['log2FC'],
        color=[category_colors[c] for c in category_summary['category']],
        edgecolor='black'
    )
    ax2.axhline(0, color='black', linestyle='-', linewidth=0.8)
    ax2.set_ylabel('Mean Activity Change', fontsize=11)
    ax2.set_title('B) Summary by Pathway Category', fontsize=12, fontweight='bold')
    ax2.tick_params(axis='x', rotation=45)
    ax2.spines['top'].set_visible(False)
    ax2.spines['right'].set_visible(False)
    
    plt.tight_layout()
    return fig

inflammation_fig = plot_inflammation_summary(pathway_stats, inflammation_pathways)
plt.savefig("inflammation_pathway_summary.pdf", dpi=300, bbox_inches='tight')
plt.show()

#=============================================================================
# 8. EXPORT RESULTS
#=============================================================================

# Save pathway activities
pathway_acts.to_csv("pathway_activities.csv")

# Save statistics
pathway_stats.to_csv("pathway_statistics.csv", index=False)

# Summary for manuscript
print("\n" + "="*60)
print("SUMMARY FOR MANUSCRIPT")
print("="*60)

sig_pathways = pathway_stats[pathway_stats['significant']]
print(f"\nSignificantly altered pathways (adj.p < 0.05): {len(sig_pathways)}")

for _, row in sig_pathways.iterrows():
    direction = "↑" if row['log2FC'] > 0 else "↓"
    print(f"  {row['pathway']}: {direction} (ΔActivity={row['log2FC']:.2f}, p.adj={row['p_adjusted']:.2e})")

# CTCL-relevant interpretation
print("\n--- CTCL-Relevant Interpretation ---")
for pathway in ['JAK-STAT', 'NFkB', 'PI3K', 'MAPK']:
    if pathway in pathway_stats['pathway'].values:
        row = pathway_stats[pathway_stats['pathway'] == pathway].iloc[0]
        status = "INCREASED" if row['log2FC'] > 0 else "DECREASED"
        sig = "(significant)" if row['significant'] else "(not significant)"
        print(f"{pathway}: {status} upon IQDMA treatment {sig}")