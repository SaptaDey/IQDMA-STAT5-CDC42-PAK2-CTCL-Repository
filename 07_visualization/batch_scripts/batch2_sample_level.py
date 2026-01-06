#!/usr/bin/env python3
"""
================================================================================
PXD035699 IQDMA-SeAx CTCL Proteomics - Batch 2: Sample-Level Visualizations
================================================================================

Generates 13 sample-level figures (2.1-2.13) for Category 2:
- Dimensionality Reduction: PCA, t-SNE, UMAP, MDS
- Clustering: Hierarchical dendrograms, correlation heatmaps
- Quality Metrics: CV analysis, replicate correlation

CRITICAL: All figures show INDIVIDUAL replicates (11 samples), not aggregated.

VERSION: 1.0 | DATE: 2025-12-18
Author: Claude AI Assistant

Usage:
    cd /mnt/storage_4t/pxdo35699_SPS_deep_2025
    source .venv_visualization/bin/activate
    python Scripts_30112025/phase_5_visualization/batch2_sample_level.py

Output:
    Visualization_30112025/02_sample_level/fig_2_*.png

Dependencies:
    - sklearn (PCA, MDS, StandardScaler, TSNE)
    - umap-learn (UMAP)
    - scipy (hierarchical clustering, distance)
    - plotly (3D interactive PCA)
    - seaborn (clustermaps)
================================================================================
"""

import sys
import os
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
from scipy import stats
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import pdist, squareform
from scipy.spatial import ConvexHull
from matplotlib.patches import Polygon, Ellipse
from matplotlib.colors import to_rgba

# Machine learning imports
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.manifold import TSNE, MDS

# Optional imports with fallback
try:
    import umap
    UMAP_AVAILABLE = True
except ImportError:
    UMAP_AVAILABLE = False
    print("Warning: umap-learn not available. Figure 2.6 will be skipped.")

try:
    import plotly.graph_objects as go
    import plotly.express as px
    PLOTLY_AVAILABLE = True
except ImportError:
    PLOTLY_AVAILABLE = False
    print("Warning: plotly not available. Figure 2.2 will be static only.")

# Suppress warnings
warnings.filterwarnings('ignore', category=FutureWarning)
warnings.filterwarnings('ignore', category=UserWarning)

# Project configuration
sys.path.insert(0, '/mnt/storage_4t/pxdo35699_SPS_deep_2025/Scripts_30112025/phase_5_visualization')
from config_visualization_v2 import (
    setup_matplotlib, create_output_directories, save_figure,
    INPUT_FILES, OUTPUT_SUBDIRS, GROUP_COLORS, GROUP_ORDER,
    TMT_DESIGN, SAMPLE_COLUMNS, FIGURE_DPI, FIGURE_SIZES,
    FONT_SIZE_TITLE, FONT_SIZE_LABEL, FONT_SIZE_TICK, FONT_SIZE_LEGEND,
    get_group_from_channel, print_section_header, print_subsection,
    BASE_DIR, PHASE4_QRILC_DIR, REPLICATE_COUNTS
)

#===============================================================================
# DATA LOADING FUNCTIONS
#===============================================================================

def get_intensity_columns(df):
    """
    Extract TMT intensity columns from dataframe, excluding metadata.

    Returns:
    --------
    list : Column names containing TMT intensities
    """
    intensity_cols = [col for col in df.columns
                     if col.startswith('Intensity ')
                     and 'Virtual' not in col
                     and 'Reference' not in col]
    return intensity_cols


def load_qrilc_matrix():
    """
    Load QRILC-imputed log2 intensity matrix.

    Returns:
    --------
    tuple : (DataFrame, list of intensity column names)
    """
    file_path = INPUT_FILES['matrix_qrilc_log2']

    if not file_path.exists():
        raise FileNotFoundError(f"QRILC matrix not found: {file_path}")

    df = pd.read_csv(file_path, sep='\t')
    print(f"  Loaded QRILC matrix: {len(df):,} proteins")

    intensity_cols = get_intensity_columns(df)
    print(f"  Intensity columns: {len(intensity_cols)}")

    return df, intensity_cols


#===============================================================================
# HELPER FUNCTIONS
#===============================================================================

def add_cluster_boundaries(ax, coords_dict, colors_dict, alpha=0.15, scale=1.5):
    """
    Add dotted ellipse boundaries with translucent fill for each group.
    [FIX v7.7] Changed from convex hull to ellipses for oval shapes.

    Parameters:
    -----------
    ax : matplotlib axes
        The axes to draw on
    coords_dict : dict
        {group_name: np.array of (x, y) coordinates}
    colors_dict : dict
        {group_name: color}
    alpha : float
        Transparency for fill (default 0.15)
    scale : float
        Scale factor for ellipse size (default 1.5 to contain all points with margin)
    """
    for group, coords in coords_dict.items():
        if len(coords) < 2:
            continue  # Need at least 2 points

        color = colors_dict.get(group, '#888888')

        try:
            # Calculate center (mean of points)
            center = np.mean(coords, axis=0)

            if len(coords) == 2:
                # Special case: 2 points - create ellipse between them
                diff = coords[1] - coords[0]
                width = np.linalg.norm(diff) * 1.5
                height = width * 0.4  # Aspect ratio for 2-point ellipse
                angle = np.degrees(np.arctan2(diff[1], diff[0]))
            else:
                # Calculate covariance matrix for orientation
                cov = np.cov(coords.T)

                # Get eigenvalues and eigenvectors
                eigenvalues, eigenvectors = np.linalg.eigh(cov)

                # Sort by eigenvalue (largest first)
                order = eigenvalues.argsort()[::-1]
                eigenvalues = eigenvalues[order]
                eigenvectors = eigenvectors[:, order]

                # Calculate angle from first eigenvector
                angle = np.degrees(np.arctan2(eigenvectors[1, 0], eigenvectors[0, 0]))

                # Calculate width and height from eigenvalues
                # Scale to contain all points
                width = 2 * np.sqrt(eigenvalues[0]) * scale
                height = 2 * np.sqrt(eigenvalues[1]) * scale

                # Ensure minimum size and adjust to contain all points
                distances = np.sqrt(((coords - center) ** 2).sum(axis=1))
                max_dist = distances.max()
                min_size = max_dist * 1.3
                width = max(width, min_size)
                height = max(height, min_size * 0.5)

            # Create ellipse patch
            ellipse = Ellipse(xy=center, width=width, height=height, angle=angle,
                            facecolor=color, alpha=alpha,
                            edgecolor=color, linewidth=2,
                            linestyle='--', zorder=1)
            ax.add_patch(ellipse)

        except Exception as e:
            # Fallback: draw a simple circle around the mean
            center = np.mean(coords, axis=0)
            distances = np.sqrt(((coords - center) ** 2).sum(axis=1))
            radius = distances.max() * 1.3
            circle = Ellipse(xy=center, width=radius*2, height=radius*2, angle=0,
                           facecolor=color, alpha=alpha,
                           edgecolor=color, linewidth=2,
                           linestyle='--', zorder=1)
            ax.add_patch(circle)


def get_sample_colors(sample_names):
    """
    Map sample names to their group colors.

    Parameters:
    -----------
    sample_names : list
        List of sample names (e.g., 'Intensity Vehicle_Rep1')

    Returns:
    --------
    list : Hex color codes matching sample order
    """
    colors = []
    for sample in sample_names:
        # Remove 'Intensity ' prefix if present
        clean_name = sample.replace('Intensity ', '')
        group = get_group_from_channel(clean_name)
        colors.append(GROUP_COLORS.get(group, '#888888'))
    return colors


def get_sample_labels(sample_names, short=True):
    """
    Get display labels for samples.

    Parameters:
    -----------
    sample_names : list
        Full sample names
    short : bool
        If True, return abbreviated labels (e.g., 'V1' instead of 'Vehicle_Rep1')

    Returns:
    --------
    list : Display labels
    """
    labels = []
    for sample in sample_names:
        clean = sample.replace('Intensity ', '')
        if short:
            # Abbreviate: Vehicle_Rep1 -> V1, IQDMA_1uM_Rep1 -> 1uM_1
            if 'Vehicle' in clean:
                labels.append(f"V{clean.split('Rep')[-1]}")
            elif '10uM' in clean:
                labels.append(f"10_{clean.split('Rep')[-1]}")
            elif '2.5uM' in clean:
                labels.append(f"2.5_{clean.split('Rep')[-1]}")
            elif '1uM' in clean:
                labels.append(f"1_{clean.split('Rep')[-1]}")
            else:
                labels.append(clean.split('_')[-1])
        else:
            labels.append(clean)
    return labels


def prepare_pca_data(df, intensity_cols, scale=True):
    """
    Prepare data matrix for PCA and other dimensionality reduction.

    Parameters:
    -----------
    df : pd.DataFrame
        Data with proteins as rows
    intensity_cols : list
        Columns to use for analysis
    scale : bool
        If True, apply z-score standardization

    Returns:
    --------
    tuple : (scaled_data as array with samples as rows, sample_names)
    """
    # Extract intensity matrix and transpose (samples as rows)
    intensity_matrix = df[intensity_cols].T.values
    sample_names = intensity_cols

    if scale:
        scaler = StandardScaler()
        scaled_data = scaler.fit_transform(intensity_matrix)
    else:
        scaled_data = intensity_matrix

    return scaled_data, sample_names


def add_group_legend(ax, title='Treatment Group', loc='best'):
    """
    Add a group color legend to axes.

    Parameters:
    -----------
    ax : matplotlib.axes.Axes
        Axes to add legend to
    title : str
        Legend title
    loc : str
        Legend location
    """
    handles = []
    for group in GROUP_ORDER:
        handle = mpatches.Patch(color=GROUP_COLORS[group], label=group)
        handles.append(handle)
    ax.legend(handles=handles, title=title, loc=loc, fontsize=FONT_SIZE_LEGEND)


#===============================================================================
# FIGURE 2.1: PCA 2D
#===============================================================================

def fig_2_1_pca_2d(df, intensity_cols):
    """
    Figure 2.1: PCA 2D - Principal Component Analysis

    Shows sample distribution in PC1 vs PC2 space with variance explained.
    """
    print_subsection("Figure 2.1: PCA 2D")

    # Prepare data
    scaled_data, sample_names = prepare_pca_data(df, intensity_cols, scale=True)

    # Fit PCA
    pca = PCA(n_components=min(len(sample_names), 11))
    pca_result = pca.fit_transform(scaled_data)

    # Get colors
    colors = get_sample_colors(sample_names)
    labels = get_sample_labels(sample_names, short=True)

    # Create figure
    fig, ax = plt.subplots(figsize=FIGURE_SIZES['pca'])

    # Plot each sample
    for i, (sample, color, label) in enumerate(zip(sample_names, colors, labels)):
        ax.scatter(pca_result[i, 0], pca_result[i, 1],
                   c=color, s=200, edgecolors='white', linewidth=2, zorder=3)
        ax.annotate(label, (pca_result[i, 0], pca_result[i, 1]),
                    fontsize=9, ha='center', va='bottom',
                    xytext=(0, 8), textcoords='offset points')

    # [FIX v7.6] Add cluster boundaries with translucent fill
    groups = [get_group_from_channel(s.replace('Intensity ', '')) for s in sample_names]
    coords_by_group = {}
    for group in GROUP_ORDER:
        mask = np.array([g == group for g in groups])
        if mask.any():
            coords_by_group[group] = pca_result[mask, :2]
    add_cluster_boundaries(ax, coords_by_group, GROUP_COLORS, alpha=0.15)

    # Add group legend
    add_group_legend(ax, title='Treatment', loc='upper right')

    # Labels with variance explained
    var_pc1 = pca.explained_variance_ratio_[0] * 100
    var_pc2 = pca.explained_variance_ratio_[1] * 100
    ax.set_xlabel(f'PC1 ({var_pc1:.1f}%)', fontsize=FONT_SIZE_LABEL)
    ax.set_ylabel(f'PC2 ({var_pc2:.1f}%)', fontsize=FONT_SIZE_LABEL)
    ax.set_title('PCA: Sample Distribution by IQDMA Treatment',
                 fontsize=FONT_SIZE_TITLE, fontweight='bold')

    # Add grid
    ax.grid(True, alpha=0.3, linestyle='--')
    ax.axhline(y=0, color='gray', linestyle='-', linewidth=0.5, alpha=0.5)
    ax.axvline(x=0, color='gray', linestyle='-', linewidth=0.5, alpha=0.5)

    plt.tight_layout()
    save_figure(fig, 'fig_2_1_pca_2d', output_subdir='samples')
    plt.close(fig)

    print(f"  PC1 variance: {var_pc1:.1f}%, PC2 variance: {var_pc2:.1f}%")
    print(f"  Total variance (PC1+PC2): {var_pc1 + var_pc2:.1f}%")

    return pca, pca_result


#===============================================================================
# FIGURE 2.2: PCA 3D Interactive
#===============================================================================

def fig_2_2_pca_3d_interactive(df, intensity_cols):
    """
    Figure 2.2: PCA 3D - Interactive 3D PCA plot

    Creates both interactive HTML and static PNG versions.
    """
    print_subsection("Figure 2.2: PCA 3D Interactive")

    # Prepare data
    scaled_data, sample_names = prepare_pca_data(df, intensity_cols, scale=True)

    # Fit PCA with 3 components
    pca = PCA(n_components=3)
    pca_result = pca.fit_transform(scaled_data)

    # Get group info
    groups = [get_group_from_channel(s.replace('Intensity ', '')) for s in sample_names]
    colors = get_sample_colors(sample_names)
    labels = get_sample_labels(sample_names, short=True)

    # Variance explained
    var_pc1 = pca.explained_variance_ratio_[0] * 100
    var_pc2 = pca.explained_variance_ratio_[1] * 100
    var_pc3 = pca.explained_variance_ratio_[2] * 100

    if PLOTLY_AVAILABLE:
        # Create interactive plotly figure
        fig = go.Figure()

        for group in GROUP_ORDER:
            mask = [g == group for g in groups]
            indices = [i for i, m in enumerate(mask) if m]

            # Add scatter points
            fig.add_trace(go.Scatter3d(
                x=[pca_result[i, 0] for i in indices],
                y=[pca_result[i, 1] for i in indices],
                z=[pca_result[i, 2] for i in indices],
                mode='markers+text',
                marker=dict(size=12, color=GROUP_COLORS[group],
                           line=dict(width=2, color='white')),
                text=[labels[i] for i in indices],
                textposition='top center',
                name=group
            ))

            # [FIX v7.7] Add 3D ellipsoid boundary for each group
            if len(indices) >= 2:
                group_coords = pca_result[indices]
                center = np.mean(group_coords, axis=0)

                # Create ellipsoid mesh
                u = np.linspace(0, 2 * np.pi, 20)
                v = np.linspace(0, np.pi, 10)

                if len(indices) >= 3:
                    # Calculate covariance-based radii
                    cov = np.cov(group_coords.T)
                    eigenvalues, _ = np.linalg.eigh(cov)
                    radii = np.sqrt(np.abs(eigenvalues)) * 2.0
                else:
                    # 2 points: use distance-based radii
                    dist = np.linalg.norm(group_coords[1] - group_coords[0])
                    radii = [dist * 0.8, dist * 0.4, dist * 0.4]

                x_ell = center[0] + radii[0] * np.outer(np.cos(u), np.sin(v))
                y_ell = center[1] + radii[1] * np.outer(np.sin(u), np.sin(v))
                z_ell = center[2] + radii[2] * np.outer(np.ones(np.size(u)), np.cos(v))

                rgba_color = to_rgba(GROUP_COLORS[group], alpha=0.15)
                fig.add_trace(go.Surface(
                    x=x_ell, y=y_ell, z=z_ell,
                    opacity=0.15,
                    colorscale=[[0, GROUP_COLORS[group]], [1, GROUP_COLORS[group]]],
                    showscale=False,
                    name=f'{group} boundary',
                    showlegend=False
                ))

        fig.update_layout(
            title=dict(text='3D PCA: Sample Distribution by IQDMA Treatment',
                      font=dict(size=18)),
            scene=dict(
                xaxis_title=f'PC1 ({var_pc1:.1f}%)',
                yaxis_title=f'PC2 ({var_pc2:.1f}%)',
                zaxis_title=f'PC3 ({var_pc3:.1f}%)'
            ),
            legend=dict(title='Treatment'),
            width=900, height=700
        )

        # Save interactive HTML
        html_path = OUTPUT_SUBDIRS['samples'] / 'fig_2_2_pca_3d_interactive.html'
        fig.write_html(str(html_path))
        print(f"  Saved interactive: {html_path}")

    # Create static matplotlib 3D version
    from mpl_toolkits.mplot3d import Axes3D

    fig_static = plt.figure(figsize=(10, 8))
    ax = fig_static.add_subplot(111, projection='3d')

    # [FIX v7.7] Add 3D ellipsoid wireframes for each group
    for group in GROUP_ORDER:
        mask = np.array([g == group for g in groups])
        indices = np.where(mask)[0]

        if len(indices) >= 2:
            group_coords = pca_result[indices]
            center = np.mean(group_coords, axis=0)

            # Create ellipsoid wireframe
            u = np.linspace(0, 2 * np.pi, 20)
            v = np.linspace(0, np.pi, 10)

            if len(indices) >= 3:
                cov = np.cov(group_coords.T)
                eigenvalues, _ = np.linalg.eigh(cov)
                radii = np.sqrt(np.abs(eigenvalues)) * 2.0
            else:
                dist = np.linalg.norm(group_coords[1] - group_coords[0])
                radii = [dist * 0.8, dist * 0.4, dist * 0.4]

            x_ell = center[0] + radii[0] * np.outer(np.cos(u), np.sin(v))
            y_ell = center[1] + radii[1] * np.outer(np.sin(u), np.sin(v))
            z_ell = center[2] + radii[2] * np.outer(np.ones(np.size(u)), np.cos(v))

            ax.plot_surface(x_ell, y_ell, z_ell, color=GROUP_COLORS[group],
                          alpha=0.15, linewidth=0)

    # Plot scatter points on top
    for i, (sample, color, label) in enumerate(zip(sample_names, colors, labels)):
        ax.scatter(pca_result[i, 0], pca_result[i, 1], pca_result[i, 2],
                   c=color, s=150, edgecolors='white', linewidth=1, zorder=10)
        ax.text(pca_result[i, 0], pca_result[i, 1], pca_result[i, 2],
                label, fontsize=8, zorder=11)

    ax.set_xlabel(f'PC1 ({var_pc1:.1f}%)', fontsize=FONT_SIZE_LABEL)
    ax.set_ylabel(f'PC2 ({var_pc2:.1f}%)', fontsize=FONT_SIZE_LABEL)
    ax.set_zlabel(f'PC3 ({var_pc3:.1f}%)', fontsize=FONT_SIZE_LABEL)
    ax.set_title('3D PCA: Sample Distribution', fontsize=FONT_SIZE_TITLE, fontweight='bold')

    # Add legend
    handles = [mpatches.Patch(color=GROUP_COLORS[g], label=g) for g in GROUP_ORDER]
    ax.legend(handles=handles, title='Treatment', loc='upper left')

    plt.tight_layout()
    save_figure(fig_static, 'fig_2_2_pca_3d_static', output_subdir='samples')
    plt.close(fig_static)

    print(f"  PC1: {var_pc1:.1f}%, PC2: {var_pc2:.1f}%, PC3: {var_pc3:.1f}%")
    print(f"  Total variance (PC1-3): {var_pc1 + var_pc2 + var_pc3:.1f}%")

    return pca


#===============================================================================
# FIGURE 2.3: PCA Scree Plot
#===============================================================================

def fig_2_3_pca_scree(df, intensity_cols):
    """
    Figure 2.3: PCA Scree Plot - Variance explained per PC

    Shows individual and cumulative variance explained.
    """
    print_subsection("Figure 2.3: PCA Scree Plot")

    # Prepare data
    scaled_data, sample_names = prepare_pca_data(df, intensity_cols, scale=True)

    # Fit PCA with all components
    n_components = min(len(sample_names), len(df))
    pca = PCA(n_components=n_components)
    pca.fit(scaled_data)

    # Get variance data
    var_explained = pca.explained_variance_ratio_ * 100
    cumulative_var = np.cumsum(var_explained)
    n_pcs = len(var_explained)

    # Create figure with dual y-axis
    fig, ax1 = plt.subplots(figsize=FIGURE_SIZES['single'])

    # Bar plot for individual variance
    x = np.arange(1, n_pcs + 1)
    bars = ax1.bar(x, var_explained, color='#3D85C6', edgecolor='black',
                   linewidth=0.5, alpha=0.8, label='Individual')
    ax1.set_xlabel('Principal Component', fontsize=FONT_SIZE_LABEL)
    ax1.set_ylabel('Variance Explained (%)', fontsize=FONT_SIZE_LABEL, color='#3D85C6')
    ax1.tick_params(axis='y', labelcolor='#3D85C6')
    ax1.set_xticks(x)
    ax1.set_xticklabels([f'PC{i}' for i in x], rotation=45, ha='right')

    # Line plot for cumulative variance
    ax2 = ax1.twinx()
    ax2.plot(x, cumulative_var, 'o-', color='#E07A5F', linewidth=2,
             markersize=8, label='Cumulative')
    ax2.set_ylabel('Cumulative Variance (%)', fontsize=FONT_SIZE_LABEL, color='#E07A5F')
    ax2.tick_params(axis='y', labelcolor='#E07A5F')
    ax2.set_ylim(0, 105)

    # Add 80% and 95% threshold lines
    ax2.axhline(y=80, color='gray', linestyle='--', linewidth=1, alpha=0.7)
    ax2.axhline(y=95, color='gray', linestyle=':', linewidth=1, alpha=0.7)
    ax2.text(n_pcs + 0.2, 80, '80%', va='center', fontsize=9, color='gray')
    ax2.text(n_pcs + 0.2, 95, '95%', va='center', fontsize=9, color='gray')

    # Title and legend
    ax1.set_title('PCA Scree Plot: Variance Explained',
                  fontsize=FONT_SIZE_TITLE, fontweight='bold')

    # Combined legend
    lines1, labels1 = ax1.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax1.legend(lines1 + lines2, labels1 + labels2, loc='center right')

    plt.tight_layout()
    save_figure(fig, 'fig_2_3_pca_scree', output_subdir='samples')
    plt.close(fig)

    # Find number of PCs for 80% and 95% variance
    n_80 = np.argmax(cumulative_var >= 80) + 1
    n_95 = np.argmax(cumulative_var >= 95) + 1

    print(f"  PCs for 80% variance: {n_80}")
    print(f"  PCs for 95% variance: {n_95}")
    print(f"  PC1: {var_explained[0]:.1f}%, PC2: {var_explained[1]:.1f}%")

    return pca


#===============================================================================
# FIGURE 2.4: PCA Loadings
#===============================================================================

def fig_2_4_pca_loadings(df, intensity_cols, n_top=20):
    """
    Figure 2.4: PCA Loadings - Top proteins driving PC1 and PC2

    Shows the proteins with highest absolute loadings on each PC.
    """
    print_subsection("Figure 2.4: PCA Loadings")

    # Prepare data
    scaled_data, sample_names = prepare_pca_data(df, intensity_cols, scale=True)

    # Fit PCA
    pca = PCA(n_components=2)
    pca.fit(scaled_data)

    # Get loadings (components are in protein space)
    # loadings shape: (n_components, n_features) where n_features = n_proteins
    loadings = pca.components_.T  # Transpose to (n_proteins, n_components)

    # Get protein names
    protein_names = df['Protein'].values if 'Protein' in df.columns else df.index.values

    # Create DataFrame for easier handling
    loading_df = pd.DataFrame({
        'Protein': protein_names,
        'PC1': loadings[:, 0],
        'PC2': loadings[:, 1],
        'PC1_abs': np.abs(loadings[:, 0]),
        'PC2_abs': np.abs(loadings[:, 1])
    })

    # Get top proteins for each PC
    top_pc1 = loading_df.nlargest(n_top, 'PC1_abs').copy()
    top_pc2 = loading_df.nlargest(n_top, 'PC2_abs').copy()

    # Extract gene names from protein IDs
    def get_gene_name(protein_id):
        """Extract gene name from UniProt-style protein ID."""
        if pd.isna(protein_id):
            return 'Unknown'
        parts = str(protein_id).split('|')
        if len(parts) >= 3:
            return parts[2].split('_')[0]
        return str(protein_id)[:15]

    top_pc1['Gene'] = top_pc1['Protein'].apply(get_gene_name)
    top_pc2['Gene'] = top_pc2['Protein'].apply(get_gene_name)

    # Sort by actual loading value (not absolute)
    top_pc1 = top_pc1.sort_values('PC1')
    top_pc2 = top_pc2.sort_values('PC2')

    # Create figure
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 10))

    # PC1 loadings
    colors_pc1 = ['#D62828' if x > 0 else '#1D3557' for x in top_pc1['PC1']]
    ax1.barh(range(len(top_pc1)), top_pc1['PC1'], color=colors_pc1, edgecolor='black', linewidth=0.5)
    ax1.set_yticks(range(len(top_pc1)))
    ax1.set_yticklabels(top_pc1['Gene'], fontsize=9)
    ax1.axvline(x=0, color='black', linewidth=0.5)
    ax1.set_xlabel('Loading', fontsize=FONT_SIZE_LABEL)
    ax1.set_title(f'Top {n_top} PC1 Loadings', fontsize=FONT_SIZE_TITLE, fontweight='bold')

    # PC2 loadings
    colors_pc2 = ['#D62828' if x > 0 else '#1D3557' for x in top_pc2['PC2']]
    ax2.barh(range(len(top_pc2)), top_pc2['PC2'], color=colors_pc2, edgecolor='black', linewidth=0.5)
    ax2.set_yticks(range(len(top_pc2)))
    ax2.set_yticklabels(top_pc2['Gene'], fontsize=9)
    ax2.axvline(x=0, color='black', linewidth=0.5)
    ax2.set_xlabel('Loading', fontsize=FONT_SIZE_LABEL)
    ax2.set_title(f'Top {n_top} PC2 Loadings', fontsize=FONT_SIZE_TITLE, fontweight='bold')

    # Add legend
    legend_elements = [mpatches.Patch(color='#D62828', label='Positive'),
                       mpatches.Patch(color='#1D3557', label='Negative')]
    fig.legend(handles=legend_elements, loc='upper center', ncol=2,
               bbox_to_anchor=(0.5, 0.02), fontsize=FONT_SIZE_LEGEND)

    plt.suptitle('PCA Loadings: Proteins Driving Sample Separation',
                 fontsize=FONT_SIZE_TITLE + 2, fontweight='bold', y=1.02)
    plt.tight_layout()
    save_figure(fig, 'fig_2_4_pca_loadings', output_subdir='samples')
    plt.close(fig)

    print(f"  Top PC1 genes: {', '.join(top_pc1['Gene'].head(5).tolist())}")
    print(f"  Top PC2 genes: {', '.join(top_pc2['Gene'].head(5).tolist())}")

    return top_pc1, top_pc2


#===============================================================================
# FIGURE 2.5: t-SNE
#===============================================================================

def fig_2_5_tsne(df, intensity_cols):
    """
    Figure 2.5: t-SNE - t-Distributed Stochastic Neighbor Embedding

    2D embedding using t-SNE. Note: perplexity must be < n_samples.
    """
    print_subsection("Figure 2.5: t-SNE")

    # Prepare data
    scaled_data, sample_names = prepare_pca_data(df, intensity_cols, scale=True)
    n_samples = len(sample_names)

    # t-SNE with perplexity < n_samples
    # For 11 samples, perplexity should be 3-5
    perplexity = min(5, n_samples - 1)
    print(f"  Using perplexity={perplexity} (n_samples={n_samples})")

    tsne = TSNE(n_components=2, perplexity=perplexity, random_state=42,
                max_iter=1000, learning_rate='auto', init='pca')
    tsne_result = tsne.fit_transform(scaled_data)

    # Get colors and labels
    colors = get_sample_colors(sample_names)
    labels = get_sample_labels(sample_names, short=True)

    # Create figure
    fig, ax = plt.subplots(figsize=FIGURE_SIZES['pca'])

    # Plot each sample
    for i, (sample, color, label) in enumerate(zip(sample_names, colors, labels)):
        ax.scatter(tsne_result[i, 0], tsne_result[i, 1],
                   c=color, s=200, edgecolors='white', linewidth=2, zorder=3)
        ax.annotate(label, (tsne_result[i, 0], tsne_result[i, 1]),
                    fontsize=9, ha='center', va='bottom',
                    xytext=(0, 8), textcoords='offset points')

    # [FIX v7.6] Add cluster boundaries with translucent fill
    groups = [get_group_from_channel(s.replace('Intensity ', '')) for s in sample_names]
    coords_by_group = {}
    for group in GROUP_ORDER:
        mask = np.array([g == group for g in groups])
        if mask.any():
            coords_by_group[group] = tsne_result[mask]
    add_cluster_boundaries(ax, coords_by_group, GROUP_COLORS, alpha=0.15)

    # Add legend
    add_group_legend(ax, title='Treatment', loc='upper right')

    ax.set_xlabel('t-SNE 1', fontsize=FONT_SIZE_LABEL)
    ax.set_ylabel('t-SNE 2', fontsize=FONT_SIZE_LABEL)
    ax.set_title(f't-SNE: Sample Embedding (perplexity={perplexity})',
                 fontsize=FONT_SIZE_TITLE, fontweight='bold')
    ax.grid(True, alpha=0.3, linestyle='--')

    plt.tight_layout()
    save_figure(fig, 'fig_2_5_tsne', output_subdir='samples')
    plt.close(fig)

    print(f"  t-SNE complete (KL divergence: {tsne.kl_divergence_:.4f})")

    return tsne_result


#===============================================================================
# FIGURE 2.6: UMAP
#===============================================================================

def fig_2_6_umap(df, intensity_cols):
    """
    Figure 2.6: UMAP - Uniform Manifold Approximation and Projection

    2D embedding using UMAP. Note: n_neighbors should be small for 11 samples.
    """
    print_subsection("Figure 2.6: UMAP")

    if not UMAP_AVAILABLE:
        print("  SKIPPED: umap-learn not installed")
        return None

    # Prepare data
    scaled_data, sample_names = prepare_pca_data(df, intensity_cols, scale=True)
    n_samples = len(sample_names)

    # UMAP with n_neighbors < n_samples
    n_neighbors = min(5, n_samples - 1)
    print(f"  Using n_neighbors={n_neighbors} (n_samples={n_samples})")

    reducer = umap.UMAP(n_neighbors=n_neighbors, min_dist=0.3,
                        random_state=42, n_components=2)
    umap_result = reducer.fit_transform(scaled_data)

    # Get colors and labels
    colors = get_sample_colors(sample_names)
    labels = get_sample_labels(sample_names, short=True)

    # Create figure
    fig, ax = plt.subplots(figsize=FIGURE_SIZES['pca'])

    # Plot each sample
    for i, (sample, color, label) in enumerate(zip(sample_names, colors, labels)):
        ax.scatter(umap_result[i, 0], umap_result[i, 1],
                   c=color, s=200, edgecolors='white', linewidth=2, zorder=3)
        ax.annotate(label, (umap_result[i, 0], umap_result[i, 1]),
                    fontsize=9, ha='center', va='bottom',
                    xytext=(0, 8), textcoords='offset points')

    # [FIX v7.6] Add cluster boundaries with translucent fill
    groups = [get_group_from_channel(s.replace('Intensity ', '')) for s in sample_names]
    coords_by_group = {}
    for group in GROUP_ORDER:
        mask = np.array([g == group for g in groups])
        if mask.any():
            coords_by_group[group] = umap_result[mask]
    add_cluster_boundaries(ax, coords_by_group, GROUP_COLORS, alpha=0.15)

    # Add legend
    add_group_legend(ax, title='Treatment', loc='upper right')

    ax.set_xlabel('UMAP 1', fontsize=FONT_SIZE_LABEL)
    ax.set_ylabel('UMAP 2', fontsize=FONT_SIZE_LABEL)
    ax.set_title(f'UMAP: Sample Embedding (n_neighbors={n_neighbors})',
                 fontsize=FONT_SIZE_TITLE, fontweight='bold')
    ax.grid(True, alpha=0.3, linestyle='--')

    plt.tight_layout()
    save_figure(fig, 'fig_2_6_umap', output_subdir='samples')
    plt.close(fig)

    print(f"  UMAP complete")

    return umap_result


#===============================================================================
# FIGURE 2.7: Hierarchical Clustering Dendrogram
#===============================================================================

def fig_2_7_hierarchical_dendrogram(df, intensity_cols):
    """
    Figure 2.7: Hierarchical Clustering Dendrogram

    Shows sample relationships via hierarchical clustering with Ward linkage.
    """
    print_subsection("Figure 2.7: Hierarchical Clustering Dendrogram")

    # Prepare data
    scaled_data, sample_names = prepare_pca_data(df, intensity_cols, scale=True)

    # Get display labels
    labels = get_sample_labels(sample_names, short=False)

    # Calculate linkage
    Z = linkage(scaled_data, method='ward')

    # Create figure
    fig, ax = plt.subplots(figsize=(14, 8))

    # Plot dendrogram
    dn = dendrogram(Z, labels=labels, leaf_rotation=45, leaf_font_size=11,
                    above_threshold_color='gray', ax=ax)

    # Color leaf labels by group
    ax_labels = ax.get_xticklabels()
    for lbl in ax_labels:
        sample_name = lbl.get_text()
        group = get_group_from_channel(sample_name)
        lbl.set_color(GROUP_COLORS.get(group, 'black'))
        lbl.set_fontweight('bold')

    ax.set_xlabel('Sample', fontsize=FONT_SIZE_LABEL)
    ax.set_ylabel('Distance (Ward)', fontsize=FONT_SIZE_LABEL)
    ax.set_title('Hierarchical Clustering: Sample Relationships',
                 fontsize=FONT_SIZE_TITLE, fontweight='bold')

    # Add legend for group colors
    handles = [mpatches.Patch(color=GROUP_COLORS[g], label=g) for g in GROUP_ORDER]
    ax.legend(handles=handles, title='Treatment', loc='upper right',
              fontsize=FONT_SIZE_LEGEND)

    plt.tight_layout()
    save_figure(fig, 'fig_2_7_hierarchical_dendrogram', output_subdir='samples')
    plt.close(fig)

    print(f"  Dendrogram complete (Ward linkage)")

    return Z


#===============================================================================
# FIGURE 2.8: Sample Correlation Heatmap (Pearson)
#===============================================================================

def fig_2_8_correlation_heatmap_pearson(df, intensity_cols):
    """
    Figure 2.8: Sample Correlation Heatmap (Pearson)

    Shows pairwise Pearson correlations between all samples.
    """
    print_subsection("Figure 2.8: Correlation Heatmap (Pearson)")

    # Get intensity data
    intensity_matrix = df[intensity_cols]

    # Calculate Pearson correlation
    corr_matrix = intensity_matrix.corr(method='pearson')

    # [FIX v7.8] Sort samples serially by group order then replicate
    def sort_key(col_name):
        label = col_name.replace('Intensity ', '')
        group = get_group_from_channel(label)
        group_idx = GROUP_ORDER.index(group) if group in GROUP_ORDER else 99
        # Extract replicate number
        rep_num = 0
        if '_Rep' in label:
            try:
                rep_num = int(label.split('_Rep')[1])
            except:
                pass
        return (group_idx, rep_num)

    sorted_cols = sorted(intensity_cols, key=sort_key)
    corr_matrix = corr_matrix.loc[sorted_cols, sorted_cols]

    # Create display labels
    labels = get_sample_labels(sorted_cols, short=False)
    corr_matrix.index = labels
    corr_matrix.columns = labels

    # Get row colors in sorted order
    row_colors = [GROUP_COLORS.get(get_group_from_channel(s), '#888888')
                  for s in labels]

    # Create clustermap without clustering to preserve serial order
    # [FIX v7.8] row/col_cluster=False, stronger colors (vmin=0.96), legend moved right
    # [FIX v7.9] Adjusted colorbar position and legend placement
    g = sns.clustermap(corr_matrix,
                       cmap='RdYlBu_r',  # More vivid colormap
                       vmin=0.96, vmax=1.0,  # Narrower range for better contrast
                       annot=True, fmt='.2f',
                       annot_kws={'size': FONT_SIZE_LEGEND - 2},
                       figsize=(14, 12),
                       linewidths=0.5, linecolor='white',
                       row_colors=row_colors,
                       col_colors=row_colors,
                       cbar_kws={'label': 'Pearson r'},
                       cbar_pos=(0.02, 0.78, 0.03, 0.15),  # Move colorbar down
                       row_cluster=False,  # Disable clustering
                       col_cluster=False)  # Keep serial order

    # [FIX v7.10] Move title up using fig.suptitle instead of ax.set_title
    g.fig.suptitle('Sample Correlation (Pearson)',
                   fontsize=FONT_SIZE_TITLE, fontweight='bold', y=1.02)

    # Rotate labels
    plt.setp(g.ax_heatmap.get_xticklabels(), rotation=45, ha='right')
    plt.setp(g.ax_heatmap.get_yticklabels(), rotation=0)

    # Add legend for group colors - top right corner outside plot
    legend_handles = [mpatches.Patch(color=GROUP_COLORS[grp], label=grp)
                      for grp in GROUP_ORDER]
    g.fig.legend(handles=legend_handles, title='Treatment',
                 loc='upper right', bbox_to_anchor=(0.98, 0.98),
                 fontsize=FONT_SIZE_LEGEND, frameon=True)

    g.savefig(OUTPUT_SUBDIRS['samples'] / 'fig_2_8_correlation_heatmap_pearson.png',
              dpi=FIGURE_DPI, bbox_inches='tight', pad_inches=0.2)
    plt.close()

    # Print statistics
    triu_indices = np.triu_indices(len(corr_matrix), k=1)
    corr_values = corr_matrix.values[triu_indices]
    print(f"  Correlation range: {corr_values.min():.3f} - {corr_values.max():.3f}")
    print(f"  Mean correlation: {corr_values.mean():.3f}")

    return corr_matrix


#===============================================================================
# FIGURE 2.9: Sample Correlation Heatmap (Spearman)
#===============================================================================

def fig_2_9_correlation_heatmap_spearman(df, intensity_cols):
    """
    Figure 2.9: Sample Correlation Heatmap (Spearman)

    Shows pairwise Spearman rank correlations between all samples.
    """
    print_subsection("Figure 2.9: Correlation Heatmap (Spearman)")

    # Get intensity data
    intensity_matrix = df[intensity_cols]

    # Calculate Spearman correlation
    corr_matrix = intensity_matrix.corr(method='spearman')

    # [FIX v7.8] Sort samples serially by group order then replicate
    def sort_key(col_name):
        label = col_name.replace('Intensity ', '')
        group = get_group_from_channel(label)
        group_idx = GROUP_ORDER.index(group) if group in GROUP_ORDER else 99
        rep_num = 0
        if '_Rep' in label:
            try:
                rep_num = int(label.split('_Rep')[1])
            except:
                pass
        return (group_idx, rep_num)

    sorted_cols = sorted(intensity_cols, key=sort_key)
    corr_matrix = corr_matrix.loc[sorted_cols, sorted_cols]

    # Create display labels
    labels = get_sample_labels(sorted_cols, short=False)
    corr_matrix.index = labels
    corr_matrix.columns = labels

    # Get row colors in sorted order
    row_colors = [GROUP_COLORS.get(get_group_from_channel(s), '#888888')
                  for s in labels]

    # Create clustermap without clustering to preserve serial order
    # [FIX v7.8] row/col_cluster=False, stronger colors, legend moved right
    # [FIX v7.9] Adjusted colorbar position and legend placement
    g = sns.clustermap(corr_matrix,
                       cmap='RdYlBu_r',  # More vivid colormap
                       vmin=0.96, vmax=1.0,  # Narrower range for better contrast
                       annot=True, fmt='.2f',
                       annot_kws={'size': FONT_SIZE_LEGEND - 2},
                       figsize=(14, 12),
                       linewidths=0.5, linecolor='white',
                       row_colors=row_colors,
                       col_colors=row_colors,
                       cbar_kws={'label': 'Spearman rho'},
                       cbar_pos=(0.02, 0.78, 0.03, 0.15),  # Move colorbar down
                       row_cluster=False,  # Disable clustering
                       col_cluster=False)  # Keep serial order

    # [FIX v7.10] Move title up using fig.suptitle instead of ax.set_title
    g.fig.suptitle('Sample Correlation (Spearman)',
                   fontsize=FONT_SIZE_TITLE, fontweight='bold', y=1.02)

    # Rotate labels
    plt.setp(g.ax_heatmap.get_xticklabels(), rotation=45, ha='right')
    plt.setp(g.ax_heatmap.get_yticklabels(), rotation=0)

    # Add legend - top right corner outside plot
    legend_handles = [mpatches.Patch(color=GROUP_COLORS[grp], label=grp)
                      for grp in GROUP_ORDER]
    g.fig.legend(handles=legend_handles, title='Treatment',
                 loc='upper right', bbox_to_anchor=(0.98, 0.98),
                 fontsize=FONT_SIZE_LEGEND, frameon=True)

    g.savefig(OUTPUT_SUBDIRS['samples'] / 'fig_2_9_correlation_heatmap_spearman.png',
              dpi=FIGURE_DPI, bbox_inches='tight', pad_inches=0.2)
    plt.close()

    # Print statistics
    triu_indices = np.triu_indices(len(corr_matrix), k=1)
    corr_values = corr_matrix.values[triu_indices]
    print(f"  Correlation range: {corr_values.min():.3f} - {corr_values.max():.3f}")
    print(f"  Mean correlation: {corr_values.mean():.3f}")

    return corr_matrix


#===============================================================================
# FIGURE 2.10: MDS
#===============================================================================

def fig_2_10_mds(df, intensity_cols):
    """
    Figure 2.10: MDS - Classical Multidimensional Scaling

    2D embedding using MDS with stress value reported.
    """
    print_subsection("Figure 2.10: MDS")

    # Prepare data
    scaled_data, sample_names = prepare_pca_data(df, intensity_cols, scale=True)

    # Fit MDS
    mds = MDS(n_components=2, random_state=42, normalized_stress='auto')
    mds_result = mds.fit_transform(scaled_data)

    # Get colors and labels
    colors = get_sample_colors(sample_names)
    labels = get_sample_labels(sample_names, short=True)

    # Create figure
    fig, ax = plt.subplots(figsize=FIGURE_SIZES['pca'])

    # Plot each sample
    for i, (sample, color, label) in enumerate(zip(sample_names, colors, labels)):
        ax.scatter(mds_result[i, 0], mds_result[i, 1],
                   c=color, s=200, edgecolors='white', linewidth=2, zorder=3)
        ax.annotate(label, (mds_result[i, 0], mds_result[i, 1]),
                    fontsize=9, ha='center', va='bottom',
                    xytext=(0, 8), textcoords='offset points')

    # [FIX v7.6] Add cluster boundaries with translucent fill
    groups = [get_group_from_channel(s.replace('Intensity ', '')) for s in sample_names]
    coords_by_group = {}
    for group in GROUP_ORDER:
        mask = np.array([g == group for g in groups])
        if mask.any():
            coords_by_group[group] = mds_result[mask]
    add_cluster_boundaries(ax, coords_by_group, GROUP_COLORS, alpha=0.15)

    # Add legend
    add_group_legend(ax, title='Treatment', loc='upper right')

    ax.set_xlabel('MDS 1', fontsize=FONT_SIZE_LABEL)
    ax.set_ylabel('MDS 2', fontsize=FONT_SIZE_LABEL)
    ax.set_title(f'MDS: Sample Embedding (stress={mds.stress_:.4f})',
                 fontsize=FONT_SIZE_TITLE, fontweight='bold')
    ax.grid(True, alpha=0.3, linestyle='--')

    plt.tight_layout()
    save_figure(fig, 'fig_2_10_mds', output_subdir='samples')
    plt.close(fig)

    print(f"  MDS complete (stress: {mds.stress_:.4f})")

    return mds_result


#===============================================================================
# FIGURE 2.11: Sample Distance Heatmap
#===============================================================================

def fig_2_11_distance_heatmap(df, intensity_cols):
    """
    Figure 2.11: Sample Distance Heatmap

    Shows pairwise Euclidean distances between all samples.
    """
    print_subsection("Figure 2.11: Sample Distance Heatmap")

    # Prepare data
    scaled_data, sample_names = prepare_pca_data(df, intensity_cols, scale=True)

    # Calculate distance matrix
    dist_condensed = pdist(scaled_data, metric='euclidean')
    dist_matrix = squareform(dist_condensed)

    # Create DataFrame with labels
    labels = get_sample_labels(sample_names, short=False)
    dist_df = pd.DataFrame(dist_matrix, index=labels, columns=labels)

    # Get row colors
    row_colors = [GROUP_COLORS.get(get_group_from_channel(s), '#888888')
                  for s in labels]

    # Create clustermap
    # [FIX v7.6] Changed fmt from .1f to .0f (integers), reduced font by 2 points
    # [FIX v7.10] Adjusted colorbar position and legend placement
    g = sns.clustermap(dist_df,
                       cmap='viridis_r',  # Reversed: darker = closer
                       annot=True, fmt='.0f',
                       annot_kws={'size': FONT_SIZE_LEGEND - 2},
                       figsize=(14, 12),
                       linewidths=0.5, linecolor='white',
                       row_colors=row_colors,
                       col_colors=row_colors,
                       cbar_kws={'label': 'Euclidean Distance'},
                       cbar_pos=(0.02, 0.78, 0.03, 0.15),  # Move colorbar down
                       dendrogram_ratio=0.15)

    # [FIX v7.10] Move title up using fig.suptitle
    g.fig.suptitle('Sample Distance Matrix (Euclidean)',
                   fontsize=FONT_SIZE_TITLE, fontweight='bold', y=1.02)

    # Rotate labels
    plt.setp(g.ax_heatmap.get_xticklabels(), rotation=45, ha='right')
    plt.setp(g.ax_heatmap.get_yticklabels(), rotation=0)

    # Add legend - top right corner
    legend_handles = [mpatches.Patch(color=GROUP_COLORS[grp], label=grp)
                      for grp in GROUP_ORDER]
    g.fig.legend(handles=legend_handles, title='Treatment',
                 loc='upper right', bbox_to_anchor=(0.98, 0.98),
                 fontsize=FONT_SIZE_LEGEND, frameon=True)

    g.savefig(OUTPUT_SUBDIRS['samples'] / 'fig_2_11_distance_heatmap.png',
              dpi=FIGURE_DPI, bbox_inches='tight', pad_inches=0.2)
    plt.close()

    # Print statistics
    triu_indices = np.triu_indices(len(dist_df), k=1)
    dist_values = dist_matrix[triu_indices]
    print(f"  Distance range: {dist_values.min():.2f} - {dist_values.max():.2f}")
    print(f"  Mean distance: {dist_values.mean():.2f}")

    return dist_df


#===============================================================================
# FIGURE 2.12: CV by Group
#===============================================================================

def fig_2_12_cv_by_group(df, intensity_cols):
    """
    Figure 2.12: CV by Group - Coefficient of Variation analysis

    Shows technical reproducibility via CV distribution per treatment group.
    CRITICAL: CV must be calculated on LINEAR scale, not log2.
    """
    print_subsection("Figure 2.12: CV by Group")

    # Get log2 intensity data
    log2_matrix = df[intensity_cols]

    # Convert to LINEAR scale for CV calculation
    # CV = SD / Mean * 100
    # Must use linear values, not log2
    linear_matrix = 2 ** log2_matrix

    # Calculate CV per protein within each group
    cv_data = []

    for group in GROUP_ORDER:
        # Find columns belonging to this group
        group_cols = [col for col in intensity_cols
                      if get_group_from_channel(col.replace('Intensity ', '')) == group]

        if len(group_cols) > 1:
            group_values = linear_matrix[group_cols]

            # Calculate CV for each protein
            cv_values = group_values.std(axis=1) / group_values.mean(axis=1) * 100

            for cv_val in cv_values:
                if not np.isnan(cv_val) and not np.isinf(cv_val):
                    cv_data.append({'Group': group, 'CV': cv_val})

    cv_df = pd.DataFrame(cv_data)

    # Create figure
    # [FIX v7.6] Increased figure width from 10 to 12 to fix cropped y-axis label
    fig, ax = plt.subplots(figsize=(12, 7))

    # Box plot
    box_props = dict(facecolor='white', alpha=0.7)
    bp = ax.boxplot([cv_df[cv_df['Group'] == g]['CV'].values for g in GROUP_ORDER],
                    positions=range(len(GROUP_ORDER)),
                    patch_artist=True,
                    widths=0.6)

    # Color boxes by group
    for patch, group in zip(bp['boxes'], GROUP_ORDER):
        patch.set_facecolor(GROUP_COLORS[group])
        patch.set_alpha(0.7)

    # Add strip plot overlay
    for i, group in enumerate(GROUP_ORDER):
        group_data = cv_df[cv_df['Group'] == group]['CV']
        jitter = np.random.normal(0, 0.08, len(group_data))
        ax.scatter(i + jitter, group_data, c='black', alpha=0.1, s=5, zorder=2)

    # Calculate and show median CV per group
    for i, group in enumerate(GROUP_ORDER):
        median_cv = cv_df[cv_df['Group'] == group]['CV'].median()
        ax.text(i, ax.get_ylim()[1] * 0.95, f'{median_cv:.1f}%',
                ha='center', va='top', fontsize=10, fontweight='bold')

    ax.set_xticks(range(len(GROUP_ORDER)))
    ax.set_xticklabels([f"{g}\n(n={REPLICATE_COUNTS.get(g, '?')})" for g in GROUP_ORDER])
    ax.set_xlabel('Treatment Group', fontsize=FONT_SIZE_LABEL)
    ax.set_ylabel('Coefficient of Variation (%)', fontsize=FONT_SIZE_LABEL)
    ax.set_title('Technical Reproducibility: CV Distribution by Treatment Group',
                 fontsize=FONT_SIZE_TITLE, fontweight='bold')

    # Add horizontal lines for reference
    ax.axhline(y=20, color='orange', linestyle='--', alpha=0.5, linewidth=1)
    ax.text(len(GROUP_ORDER) - 0.5, 21, 'CV=20%', fontsize=9, color='orange')

    # Set y-axis limit
    ax.set_ylim(0, min(100, cv_df['CV'].quantile(0.99) * 1.1))

    # [FIX v7.6] Save directly with pad_inches to prevent y-axis label cropping
    plt.tight_layout()
    output_path = OUTPUT_SUBDIRS['samples'] / 'fig_2_12_cv_by_group.png'
    fig.savefig(output_path, dpi=FIGURE_DPI, bbox_inches='tight', pad_inches=0.3,
                facecolor='white', edgecolor='none')
    print(f"  Saved: {output_path}")
    plt.close(fig)

    # Print statistics
    for group in GROUP_ORDER:
        group_cv = cv_df[cv_df['Group'] == group]['CV']
        print(f"  {group}: median CV = {group_cv.median():.1f}%, "
              f"mean CV = {group_cv.mean():.1f}%")

    return cv_df


#===============================================================================
# FIGURE 2.13: Replicate Scatter Plots
#===============================================================================

def fig_2_13_replicate_scatter(df, intensity_cols):
    """
    Figure 2.13: Replicate Scatter Plots

    Shows pairwise correlation between replicates within each group.
    """
    print_subsection("Figure 2.13: Replicate Scatter Plots")

    # Get intensity data
    intensity_matrix = df[intensity_cols]

    # Create figure with subplots for each group
    fig, axes = plt.subplots(2, 2, figsize=(12, 12))
    axes = axes.flatten()

    for idx, group in enumerate(GROUP_ORDER):
        ax = axes[idx]

        # Find columns for this group
        group_cols = [col for col in intensity_cols
                      if get_group_from_channel(col.replace('Intensity ', '')) == group]

        if len(group_cols) >= 2:
            # Get data for first two replicates
            rep1_data = intensity_matrix[group_cols[0]]
            rep2_data = intensity_matrix[group_cols[1]]

            # Calculate correlation
            r, p = stats.pearsonr(rep1_data, rep2_data)
            r2 = r ** 2

            # Scatter plot
            ax.scatter(rep1_data, rep2_data, c=GROUP_COLORS[group],
                       alpha=0.5, s=10, edgecolors='none')

            # Add diagonal line
            lims = [min(rep1_data.min(), rep2_data.min()),
                    max(rep1_data.max(), rep2_data.max())]
            ax.plot(lims, lims, 'k--', alpha=0.5, linewidth=1)

            # Labels
            rep1_label = group_cols[0].replace('Intensity ', '').split('_')[-1]
            rep2_label = group_cols[1].replace('Intensity ', '').split('_')[-1]
            ax.set_xlabel(f'{rep1_label} (log2)', fontsize=FONT_SIZE_LABEL)
            ax.set_ylabel(f'{rep2_label} (log2)', fontsize=FONT_SIZE_LABEL)
            ax.set_title(f'{group}\nr = {r:.3f}, R\u00b2 = {r2:.3f}',
                         fontsize=FONT_SIZE_TITLE, fontweight='bold')

            # Equal aspect
            ax.set_aspect('equal', adjustable='box')
            ax.set_xlim(lims)
            ax.set_ylim(lims)
        else:
            ax.text(0.5, 0.5, f'{group}\nInsufficient replicates',
                    ha='center', va='center', transform=ax.transAxes)
            ax.set_title(f'{group}', fontsize=FONT_SIZE_TITLE)

    plt.suptitle('Replicate Correlation: Technical Reproducibility',
                 fontsize=FONT_SIZE_TITLE + 2, fontweight='bold', y=1.02)
    plt.tight_layout()
    save_figure(fig, 'fig_2_13_replicate_scatter', output_subdir='samples')
    plt.close(fig)

    # Print R-squared values
    print("  Replicate correlations (R\u00b2):")
    for group in GROUP_ORDER:
        group_cols = [col for col in intensity_cols
                      if get_group_from_channel(col.replace('Intensity ', '')) == group]
        if len(group_cols) >= 2:
            r, _ = stats.pearsonr(intensity_matrix[group_cols[0]],
                                   intensity_matrix[group_cols[1]])
            print(f"    {group}: R\u00b2 = {r**2:.4f}")


#===============================================================================
# MAIN EXECUTION
#===============================================================================

def main():
    """Main execution function for Batch 2 Sample-Level Figures."""
    print_section_header("BATCH 2: Sample-Level Visualizations (2.1-2.13)")

    # Setup
    setup_matplotlib()
    create_output_directories()

    # Load data
    print_section_header("Loading Data")
    df, intensity_cols = load_qrilc_matrix()
    print(f"  Proteins: {len(df):,}")
    print(f"  Samples: {len(intensity_cols)}")

    # Track generated figures
    figures_generated = []

    # Generate figures
    print_section_header("Generating Figures")

    # Group 1: PCA
    print("\n--- Group 1: Principal Component Analysis ---")
    pca, pca_result = fig_2_1_pca_2d(df, intensity_cols)
    figures_generated.append('2.1')

    fig_2_2_pca_3d_interactive(df, intensity_cols)
    figures_generated.append('2.2')

    fig_2_3_pca_scree(df, intensity_cols)
    figures_generated.append('2.3')

    fig_2_4_pca_loadings(df, intensity_cols)
    figures_generated.append('2.4')

    # Group 2: Alternative Dimensionality Reduction
    print("\n--- Group 2: Dimensionality Reduction ---")
    fig_2_5_tsne(df, intensity_cols)
    figures_generated.append('2.5')

    fig_2_6_umap(df, intensity_cols)
    if UMAP_AVAILABLE:
        figures_generated.append('2.6')

    fig_2_10_mds(df, intensity_cols)
    figures_generated.append('2.10')

    # Group 3: Clustering & Correlation
    print("\n--- Group 3: Clustering & Correlation ---")
    fig_2_7_hierarchical_dendrogram(df, intensity_cols)
    figures_generated.append('2.7')

    fig_2_8_correlation_heatmap_pearson(df, intensity_cols)
    figures_generated.append('2.8')

    fig_2_9_correlation_heatmap_spearman(df, intensity_cols)
    figures_generated.append('2.9')

    fig_2_11_distance_heatmap(df, intensity_cols)
    figures_generated.append('2.11')

    # Group 4: Quality & Reproducibility
    print("\n--- Group 4: Quality & Reproducibility ---")
    fig_2_12_cv_by_group(df, intensity_cols)
    figures_generated.append('2.12')

    fig_2_13_replicate_scatter(df, intensity_cols)
    figures_generated.append('2.13')

    # Summary
    print_section_header("BATCH 2 COMPLETE")
    print(f"Figures generated: {len(figures_generated)}/13")
    print(f"Figures: {', '.join(figures_generated)}")
    print(f"\nOutput directory: {OUTPUT_SUBDIRS['samples']}")

    return figures_generated


if __name__ == "__main__":
    main()
