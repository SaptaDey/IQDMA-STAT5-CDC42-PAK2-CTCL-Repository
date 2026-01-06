#!/usr/bin/env python3
"""
Figure 12-SB: Enhanced Pathway Sunburst (Plotly Express)

Hierarchical sunburst using px.sunburst - the WORKING approach.

Hierarchy:
- Root: IQDMA 10µM
- Level 1: Super-categories (5)
- Level 2: Pathways (13)
- Level 3: Kinases (97)

Output: Static PNG via Kaleido (300 DPI)

Created: 2025-12-30
"""

import pandas as pd
import numpy as np
import plotly.express as px
import plotly.graph_objects as go
from pathlib import Path

# =============================================================================
# CONFIGURATION
# =============================================================================

BASE_DIR = Path('/mnt/storage_4t/pxdo35699_SPS_deep_2025')
KINOME_DIR = BASE_DIR / 'Kinome_Proteomics_Integration'
KINOME_FILE = KINOME_DIR / 'data' / 'raw' / 'kinome_screen_data.tsv'
UNION_FILE = KINOME_DIR / 'data' / 'processed' / 'kinome_28kinase_union.tsv'
OUTPUT_DIR = KINOME_DIR / 'figures'

# Figure settings
DPI = 300

# Super-category definitions
SUPER_CATEGORIES = {
    'JAK_STAT': 'SIGNALING',
    'PAK': 'SIGNALING',
    'IKK_NFkB': 'SIGNALING',
    'Rho_GTPase': 'SIGNALING',
    'PI3K_AKT_mTOR': 'PROLIFERATION',
    'MAPK_ERK': 'PROLIFERATION',
    'Cell_Cycle': 'PROLIFERATION',
    'Aurora': 'SURVIVAL',
    'PIM': 'SURVIVAL',
    'Autophagy': 'SURVIVAL',
    'RTK': 'RTK_GROWTH',
    'PKC': 'OTHER',
    'SRC_Family': 'OTHER',
}


def load_data():
    """Load and merge kinome + proteomics data."""
    print("Loading data...")

    # Load kinome screen data
    kinome_df = pd.read_csv(KINOME_FILE, sep='\t')
    print(f"  Kinome: {len(kinome_df)} kinases")

    # Load union data (28 kinases with proteomics)
    union_df = pd.read_csv(UNION_FILE, sep='\t')
    detected_count = len(union_df[union_df['Detection_Source'] != 'Not_Detected'])
    print(f"  Detected in proteomics: {detected_count}")

    # Merge
    df = kinome_df.merge(
        union_df[['Kinase', 'Detection_Source', 'Hedges_g', 'FDR', 'Effect_Category']],
        on='Kinase',
        how='left'
    )

    # Fill missing
    df['Detection_Source'] = df['Detection_Source'].fillna('Not_Detected')
    df['Effect_Category'] = df['Effect_Category'].fillna('Not_Detected')

    # Add super-category
    df['Super_Category'] = df['Pathway'].map(SUPER_CATEGORIES).fillna('OTHER')

    # Add detection status
    def get_det_status(row):
        if row['Detection_Source'] == 'Not_Detected':
            return 'Not Detected'
        elif pd.notna(row.get('FDR')) and row['FDR'] < 0.05:
            return 'Significant'
        else:
            return 'Detected NS'

    df['Detection_Status'] = df.apply(get_det_status, axis=1)

    # Add root column
    df['Root'] = 'IQDMA 10µM'

    return df


def create_sunburst_inhibition(df):
    """Create sunburst colored by inhibition %."""

    print("\nCreating inhibition-colored sunburst...")

    # Use px.sunburst - the simple working approach
    fig = px.sunburst(
        df,
        path=['Root', 'Super_Category', 'Pathway', 'Kinase'],
        values='Inhibition_Percent',
        color='Inhibition_Percent',
        color_continuous_scale='RdYlGn_r',  # Red=high inhibition, Green=low
        color_continuous_midpoint=40,
        title='<b>IQDMA Kinome Pathway Sunburst</b><br>'
              '<sup>Hierarchy: Super-category → Pathway → Kinase | Color = Inhibition %</sup>',
        hover_data={
            'Inhibition_Percent': ':.1f',
            'Clinical_Status': True,
            'Detection_Status': True,
        }
    )

    # Update layout
    fig.update_layout(
        width=1200,
        height=1200,
        font=dict(family='Arial', size=11),
        coloraxis_colorbar=dict(
            title='Inhibition %',
            tickvals=[0, 20, 40, 60, 80],
            ticktext=['0%', '20%', '40%', '60%', '80%'],
        ),
        margin=dict(l=20, r=20, t=80, b=20),
    )

    # Add annotations
    total = len(df)
    detected = len(df[df['Detection_Source'] != 'Not_Detected'])
    sig = len(df[df['Detection_Status'] == 'Significant'])

    fig.add_annotation(
        x=0.02, y=0.02, xref='paper', yref='paper',
        text=f"<b>SUMMARY</b><br>97 kinases | {detected} detected | {sig} significant",
        showarrow=False, font=dict(size=11),
        bgcolor='rgba(255,255,255,0.9)', bordercolor='#333', borderwidth=1,
        align='left'
    )

    fig.add_annotation(
        x=0.98, y=0.02, xref='paper', yref='paper',
        text=f"<b>TOP INHIBITED</b><br>ALK: 80% | PAK2: 69%<br>JAK3: 61% | BRAF: 59%",
        showarrow=False, font=dict(size=11),
        bgcolor='rgba(255,255,255,0.9)', bordercolor='#333', borderwidth=1,
        align='right'
    )

    return fig


def create_sunburst_detection(df):
    """Create sunburst colored by detection status."""

    print("\nCreating detection-colored sunburst...")

    # Map detection status to numeric for coloring
    det_map = {'Significant': 2, 'Detected NS': 1, 'Not Detected': 0}
    df['Detection_Numeric'] = df['Detection_Status'].map(det_map)

    fig = px.sunburst(
        df,
        path=['Root', 'Super_Category', 'Pathway', 'Kinase'],
        values='Inhibition_Percent',
        color='Detection_Status',
        color_discrete_map={
            'Significant': '#2ECC71',      # Green
            'Detected NS': '#F39C12',      # Yellow/Orange
            'Not Detected': '#BDC3C7',     # Gray
        },
        title='<b>IQDMA Kinome Detection Status</b><br>'
              '<sup>Hierarchy: Super-category → Pathway → Kinase | Color = Proteomics Detection</sup>',
        hover_data={
            'Inhibition_Percent': ':.1f',
            'Clinical_Status': True,
            'Effect_Category': True,
        }
    )

    fig.update_layout(
        width=1200,
        height=1200,
        font=dict(family='Arial', size=11),
        margin=dict(l=20, r=20, t=80, b=20),
        legend=dict(
            title='Detection Status',
            yanchor='bottom', y=0.02,
            xanchor='left', x=0.02,
        )
    )

    # Summary
    total = len(df)
    detected = len(df[df['Detection_Source'] != 'Not_Detected'])
    not_det = total - detected

    fig.add_annotation(
        x=0.98, y=0.02, xref='paper', yref='paper',
        text=f"<b>DETECTION GAP</b><br>{not_det} kinases ({100*not_det/total:.0f}%)<br>NOT detected in proteomics",
        showarrow=False, font=dict(size=11),
        bgcolor='rgba(255,255,255,0.9)', bordercolor='#E74C3C', borderwidth=2,
        align='right'
    )

    return fig


def create_sunburst_effect(df):
    """Create sunburst colored by effect size category."""

    print("\nCreating effect-size-colored sunburst...")

    fig = px.sunburst(
        df,
        path=['Root', 'Super_Category', 'Pathway', 'Kinase'],
        values='Inhibition_Percent',
        color='Effect_Category',
        color_discrete_map={
            'Definitive': '#08306B',   # Dark blue
            'Strong': '#2171B5',       # Blue
            'Notable': '#6BAED6',      # Light blue
            'Small': '#FDAE61',        # Orange
            'Not_Detected': '#D9D9D9', # Gray
        },
        title='<b>IQDMA Kinome Effect Sizes</b><br>'
              '<sup>Hierarchy: Super-category → Pathway → Kinase | Color = Hedges\' g Category</sup>',
        hover_data={
            'Inhibition_Percent': ':.1f',
            'Clinical_Status': True,
        }
    )

    fig.update_layout(
        width=1200,
        height=1200,
        font=dict(family='Arial', size=11),
        margin=dict(l=20, r=20, t=80, b=20),
        legend=dict(
            title="Effect Size (|Hedges' g|)",
            yanchor='bottom', y=0.02,
            xanchor='left', x=0.02,
        )
    )

    # Key findings
    fig.add_annotation(
        x=0.98, y=0.02, xref='paper', yref='paper',
        text="<b>DEFINITIVE EFFECTS</b><br>CDK7: g=-4.90 | CDC42: g=-4.49<br>ROCK2: g=-4.42 | CDK6: g=-3.05",
        showarrow=False, font=dict(size=11),
        bgcolor='rgba(255,255,255,0.9)', bordercolor='#08306B', borderwidth=2,
        align='right'
    )

    return fig


def main():
    """Generate Figure 12-SB sunburst variants."""

    print("=" * 70)
    print("Figure 12-SB: Enhanced Pathway Sunburst (Plotly Express)")
    print("=" * 70)

    # Load data
    df = load_data()

    # Ensure output directory exists
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Inhibition-colored (primary)
    fig1 = create_sunburst_inhibition(df)

    png1 = OUTPUT_DIR / 'fig_12sb_sunburst.png'
    fig1.write_image(str(png1), scale=DPI/100)
    print(f"  Saved: {png1}")

    html1 = OUTPUT_DIR / 'fig_12sb_sunburst.html'
    fig1.write_html(str(html1))
    print(f"  Saved: {html1}")

    # 2. Detection-colored
    fig2 = create_sunburst_detection(df)

    png2 = OUTPUT_DIR / 'fig_12sb_sunburst_detection.png'
    fig2.write_image(str(png2), scale=DPI/100)
    print(f"  Saved: {png2}")

    # 3. Effect-size-colored
    fig3 = create_sunburst_effect(df)

    png3 = OUTPUT_DIR / 'fig_12sb_sunburst_effect.png'
    fig3.write_image(str(png3), scale=DPI/100)
    print(f"  Saved: {png3}")

    print("\n" + "=" * 70)
    print("Figure 12-SB generation complete!")
    print("=" * 70)
    print(f"\nOutput: {OUTPUT_DIR}")
    print("  - fig_12sb_sunburst.png (inhibition %)")
    print("  - fig_12sb_sunburst.html (interactive)")
    print("  - fig_12sb_sunburst_detection.png (detection status)")
    print("  - fig_12sb_sunburst_effect.png (effect size)")


if __name__ == '__main__':
    main()
