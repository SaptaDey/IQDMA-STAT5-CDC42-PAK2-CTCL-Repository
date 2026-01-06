#!/usr/bin/env python3
"""
Figure 03: Enhanced Multi-Omics Sankey Diagram
===============================================
7-layer static Sankey - DETECTED KINASES ONLY (28 kinases)

Removes all "Not Detected" flows to maintain focus on actual data flow.

Author: Claude Code
Date: 2025-12-30
"""

import pandas as pd
import numpy as np
import plotly.graph_objects as go
import os

# ============================================================================
# CONFIGURATION
# ============================================================================

BASE_DIR = '/mnt/storage_4t/pxdo35699_SPS_deep_2025/Kinome_Proteomics_Integration'
DATA_FILE = os.path.join(BASE_DIR, 'data/processed/kinome_28kinase_union.tsv')
OUTPUT_DIR = os.path.join(BASE_DIR, 'figures')
OUTPUT_FILE = os.path.join(OUTPUT_DIR, 'fig_03_enhanced_sankey.png')

# ============================================================================
# LOAD AND FILTER DATA - DETECTED ONLY
# ============================================================================

def load_all_data():
    """Load ALL kinases - detected and undetected."""
    df = pd.read_csv(DATA_FILE, sep='\t')
    # Remove empty rows
    df = df[df['Kinase'].notna() & (df['Kinase'] != '')].copy()
    print(f"Total kinases: {len(df)}")
    print(f"Detected: {len(df[df['Detection_Source'] != 'Not_Detected'])}")
    print(f"Not Detected: {len(df[df['Detection_Source'] == 'Not_Detected'])}")
    return df

def classify_inhibition(pct):
    """Classify inhibition level."""
    if pct >= 50:
        return 'High (≥50%)'
    elif pct >= 25:
        return 'Medium (25-49%)'
    elif pct >= 10:
        return 'Low (10-24%)'
    else:
        return 'Minimal (<10%)'

def classify_effect(row):
    """Classify effect size."""
    g = row.get('Hedges_g', np.nan)
    if pd.isna(g):
        return 'Small (|g|<0.8)'
    abs_g = abs(g)
    if abs_g >= 3.0:
        return 'Definitive (|g|≥3.0)'
    elif abs_g >= 1.5:
        return 'Strong (|g|≥1.5)'
    elif abs_g >= 0.8:
        return 'Notable (|g|≥0.8)'
    else:
        return 'Small (|g|<0.8)'

def classify_fdr(row):
    """Classify FDR significance."""
    fdr = row.get('FDR', np.nan)
    if pd.isna(fdr):
        return 'NS'
    if fdr < 0.01:
        return 'FDR<0.01'
    elif fdr < 0.05:
        return 'FDR<0.05'
    else:
        return 'NS'

def classify_outcome(row):
    """Classify biological outcome for detected kinases."""
    fdr = row.get('FDR', np.nan)
    g = row.get('Hedges_g', np.nan)
    inhib = row['Kinome_Inhibition_Pct']

    significant = pd.notna(fdr) and fdr < 0.05
    strong_effect = pd.notna(g) and abs(g) >= 0.8
    high_inhib = inhib >= 25

    if significant and strong_effect and high_inhib:
        return 'Target Confirmed'
    elif significant or strong_effect:
        return 'Strong Evidence'
    else:
        return 'Detection Only'

def prepare_sankey_data():
    """Prepare Sankey data - ALL kinases for first 3 layers, detected only for last 3."""

    df = load_all_data()

    # Add classifications for ALL kinases
    df['Inhibition_Level'] = df['Kinome_Inhibition_Pct'].apply(classify_inhibition)
    df['Effect_Category'] = df.apply(classify_effect, axis=1)
    df['FDR_Category'] = df.apply(classify_fdr, axis=1)
    df['Outcome'] = df.apply(classify_outcome, axis=1)

    # Separate detected vs undetected
    detected = df[df['Detection_Source'] != 'Not_Detected'].copy()

    # Define ALL pathways (all 13 from the original)
    all_pathways = sorted(df['Kinome_Pathway'].unique())
    print(f"Total pathways: {len(all_pathways)} - {all_pathways}")

    # Define layers - first 3 use ALL kinases, last 3 use DETECTED only
    layers_all = [
        ('Clinical_Status', ['FDA_CTCL', 'FDA_Other', 'Clinical_Development', 'Preclinical_CTCL', 'Other', 'Not_Kinase']),
        ('Inhibition_Level', ['High (≥50%)', 'Medium (25-49%)', 'Low (10-24%)', 'Minimal (<10%)']),
        ('Kinome_Pathway', all_pathways),
    ]

    layers_detected = [
        ('Kinome_Pathway', all_pathways),  # Bridge layer
        ('Effect_Category', ['Definitive (|g|≥3.0)', 'Strong (|g|≥1.5)', 'Notable (|g|≥0.8)', 'Small (|g|<0.8)']),
        ('Outcome', ['Target Confirmed', 'Strong Evidence', 'Detection Only'])
    ]

    # Build node list
    nodes = []
    node_idx = {}

    # Add nodes for first 3 layers (ALL kinases)
    for layer_name, categories in layers_all:
        for cat in categories:
            count = len(df[df[layer_name] == cat])
            if count > 0:
                node_id = f"{layer_name}:{cat}"
                node_idx[node_id] = len(nodes)
                nodes.append({
                    'label': cat,
                    'layer': layer_name,
                    'count': count
                })

    # Add nodes for last 3 layers (DETECTED only) - skip Pathway as already added
    for layer_name, categories in layers_detected[1:]:  # Skip Pathway
        for cat in categories:
            count = len(detected[detected[layer_name] == cat])
            if count > 0:
                node_id = f"{layer_name}:{cat}"
                node_idx[node_id] = len(nodes)
                nodes.append({
                    'label': cat,
                    'layer': layer_name,
                    'count': count
                })

    # Build links
    links = []

    # Links for first 2 transitions (ALL kinases): Clinical→Inhibition, Inhibition→Pathway
    for i in range(len(layers_all) - 1):
        src_layer, src_cats = layers_all[i]
        tgt_layer, tgt_cats = layers_all[i + 1]

        for src_cat in src_cats:
            src_id = f"{src_layer}:{src_cat}"
            if src_id not in node_idx:
                continue

            for tgt_cat in tgt_cats:
                tgt_id = f"{tgt_layer}:{tgt_cat}"
                if tgt_id not in node_idx:
                    continue

                mask = (df[src_layer] == src_cat) & (df[tgt_layer] == tgt_cat)
                count = mask.sum()

                if count > 0:
                    links.append({
                        'source': node_idx[src_id],
                        'target': node_idx[tgt_id],
                        'value': count
                    })

    # Links for last 3 transitions (DETECTED only): Pathway→Effect, Effect→FDR, FDR→Outcome
    for i in range(len(layers_detected) - 1):
        src_layer, src_cats = layers_detected[i]
        tgt_layer, tgt_cats = layers_detected[i + 1]

        for src_cat in src_cats:
            src_id = f"{src_layer}:{src_cat}"
            if src_id not in node_idx:
                continue

            for tgt_cat in tgt_cats:
                tgt_id = f"{tgt_layer}:{tgt_cat}"
                if tgt_id not in node_idx:
                    continue

                # Use DETECTED kinases only for these flows
                mask = (detected[src_layer] == src_cat) & (detected[tgt_layer] == tgt_cat)
                count = mask.sum()

                if count > 0:
                    links.append({
                        'source': node_idx[src_id],
                        'target': node_idx[tgt_id],
                        'value': count
                    })

    # Combine all layers for reference
    all_layers = layers_all + layers_detected[1:]

    return df, nodes, links, all_layers

# ============================================================================
# NODE COLORS
# ============================================================================

def get_node_color(label, layer):
    """Get color for a node based on its label and layer."""

    colors = {
        # Clinical Status
        'FDA_CTCL': '#27AE60',
        'FDA_Other': '#3498DB',
        'Clinical_Development': '#9B59B6',
        'Preclinical_CTCL': '#E67E22',
        'Other': '#7F8C8D',
        'Not_Kinase': '#BDC3C7',

        # Inhibition Level
        'High (≥50%)': '#C0392B',
        'Medium (25-49%)': '#E74C3C',
        'Low (10-24%)': '#F39C12',
        'Minimal (<10%)': '#F1C40F',

        # Pathways (all 13)
        'Aurora': '#F781BF',
        'Autophagy': '#17BECF',
        'Cell_Cycle': '#A65628',
        'IKK_NFkB': '#BCBD22',
        'JAK_STAT': '#E41A1C',
        'MAPK_ERK': '#4DAF4A',
        'PAK': '#377EB8',
        'PI3K_AKT_mTOR': '#FF7F00',
        'PIM': '#8DA0CB',
        'PKC': '#999999',
        'Rho_GTPase': '#FC8D62',
        'RTK': '#984EA3',
        'SRC_Family': '#66C2A5',

        # Effect Size
        'Definitive (|g|≥3.0)': '#08306B',
        'Strong (|g|≥1.5)': '#2171B5',
        'Notable (|g|≥0.8)': '#4292C6',
        'Small (|g|<0.8)': '#9ECAE1',

        # FDR Significance
        'FDR<0.01': '#006D2C',
        'FDR<0.05': '#31A354',
        'NS': '#A1D99B',

        # Outcome
        'Target Confirmed': '#1A9850',
        'Strong Evidence': '#91CF60',
        'Detection Only': '#FEE08B',
    }

    return colors.get(label, '#CCCCCC')

# ============================================================================
# CREATE FIGURE
# ============================================================================

def create_figure():
    """Create the Sankey diagram for detected kinases only."""

    df, nodes, links, layers = prepare_sankey_data()

    # Prepare node data
    node_labels = [f"{n['label']} ({n['count']})" for n in nodes]
    node_colors = [get_node_color(n['label'], n['layer']) for n in nodes]

    # Calculate X positions based on layer - 5 layers now (removed FDR)
    layer_x = {
        'Clinical_Status': 0.01,
        'Inhibition_Level': 0.20,
        'Kinome_Pathway': 0.40,
        'Effect_Category': 0.60,
        'Outcome': 0.88
    }

    node_x = [layer_x[n['layer']] for n in nodes]

    # Calculate Y positions within each layer
    layer_counts = {}
    for n in nodes:
        layer = n['layer']
        if layer not in layer_counts:
            layer_counts[layer] = []
        layer_counts[layer].append(n)

    node_y = []
    for n in nodes:
        layer = n['layer']
        layer_nodes = layer_counts[layer]
        idx = layer_nodes.index(n)
        total = len(layer_nodes)
        # Y range 0.01 to 0.75 - compact vertical layout
        y = 0.01 + (0.74 * idx / max(total - 1, 1)) if total > 1 else 0.38
        node_y.append(y)

    # Prepare link data
    link_sources = [l['source'] for l in links]
    link_targets = [l['target'] for l in links]
    link_values = [l['value'] for l in links]

    # Color links based on source node (with transparency)
    def hex_to_rgba(hex_color, alpha=0.5):
        """Convert hex color to rgba string."""
        hex_color = hex_color.lstrip('#')
        r = int(hex_color[0:2], 16)
        g = int(hex_color[2:4], 16)
        b = int(hex_color[4:6], 16)
        return f'rgba({r}, {g}, {b}, {alpha})'

    link_colors = [hex_to_rgba(node_colors[l['source']], 0.5) for l in links]

    # Create figure - compact layout
    fig = go.Figure(data=[go.Sankey(
        arrangement='snap',
        node=dict(
            pad=8,
            thickness=18,
            line=dict(color="black", width=0.5),
            label=node_labels,
            color=node_colors,
            x=node_x,
            y=node_y
        ),
        link=dict(
            source=link_sources,
            target=link_targets,
            value=link_values,
            color=link_colors
        )
    )])

    # Legend annotation at bottom
    legend_text = (
        "<b>LAYERS:</b>  "
        "Clinical Status → Inhibition Level → Pathway (97 kinases) → Effect Size (Hedges' g) → Outcome (28 detected)    |    "
        "<b>13 Pathways</b> screened"
    )

    annotations = [
        dict(
            x=0.5,
            y=-0.18,
            xref="paper",
            yref="paper",
            text=legend_text,
            showarrow=False,
            font=dict(size=16, color="black"),
            align="center"
        )
    ]

    # Compact layout - no title, larger fonts, half A4 size
    fig.update_layout(
        title=None,
        font=dict(size=18),
        margin=dict(l=150, r=180, t=30, b=140),
        paper_bgcolor='white',
        plot_bgcolor='white',
        width=1800,
        height=900,
        annotations=annotations
    )

    return fig, df

# ============================================================================
# MAIN
# ============================================================================

def main():
    """Generate Figure 03."""

    print("=" * 60)
    print("Figure 03: Enhanced Multi-Omics Sankey")
    print("DETECTED KINASES ONLY (28 kinases)")
    print("=" * 60)

    os.makedirs(OUTPUT_DIR, exist_ok=True)

    fig, df = create_figure()

    # Print summary
    print("\n6-LAYER SANKEY (Detected Only):")
    print("-" * 40)
    print("Layer 1: Clinical Status")
    print("Layer 2: Inhibition Level")
    print("Layer 3: Pathway")
    print("Layer 4: Effect Size")
    print("Layer 5: FDR Significance")
    print("Layer 6: Biological Outcome")
    print("-" * 40)

    print("\nKinases by Outcome:")
    for outcome in df['Outcome'].unique():
        kinases = df[df['Outcome'] == outcome]['Kinase'].tolist()
        print(f"  {outcome}: {len(kinases)} - {', '.join(kinases[:5])}{'...' if len(kinases) > 5 else ''}")

    # Save
    print(f"\nSaving to: {OUTPUT_FILE}")
    fig.write_image(OUTPUT_FILE, width=1800, height=900, scale=2)
    print("DONE!")

    print("\n" + "=" * 60)

if __name__ == '__main__':
    main()
