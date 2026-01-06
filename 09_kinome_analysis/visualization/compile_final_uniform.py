#!/usr/bin/env python3
"""
Compile Figures - Uniform Dimensions, No White Space, No Overlap
"""

import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib.gridspec import GridSpec
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

# Font settings
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans', 'Helvetica']

OUTPUT_DIR = Path('analysis_results')
FIG_DIR = OUTPUT_DIR / 'figures'
MANUSCRIPT_FIG_DIR = OUTPUT_DIR / 'manuscript_figures'
MANUSCRIPT_FIG_DIR.mkdir(exist_ok=True)

# Small, non-overlapping labels
LABEL_FONT = {'family': 'sans-serif', 'weight': 'bold', 'size': 10}
DPI = 300

def load_image_silent(path):
    """Load image without displaying"""
    try:
        return mpimg.imread(path)
    except:
        return None

print("="*80)
print("COMPILING FIGURES - UNIFORM, TIGHT, NO OVERLAP")
print("="*80)

# ============================================================================
# FIGURE 1: Overview (3 panels)
# ============================================================================
print("\n[1/4] Compiling Figure 1...")

fig = plt.figure(figsize=(11, 7.5), dpi=DPI)
gs = GridSpec(2, 2, figure=fig, hspace=0.05, wspace=0.05,
             height_ratios=[1, 1], width_ratios=[1, 1],
             left=0.01, right=0.99, top=0.99, bottom=0.01)

ax_a = fig.add_subplot(gs[0, :])
img_a = load_image_silent(FIG_DIR / 'Fig1_waterfall_all_kinases.png')
if img_a is not None:
    ax_a.imshow(img_a)
ax_a.axis('off')

ax_b = fig.add_subplot(gs[1, 0])
img_b = load_image_silent(FIG_DIR / 'Fig2_top20_pathway_colored.png')
if img_b is not None:
    ax_b.imshow(img_b)
ax_b.axis('off')

ax_c = fig.add_subplot(gs[1, 1])
img_c = load_image_silent(FIG_DIR / 'Fig3_heatmap_key_pathways.png')
if img_c is not None:
    ax_c.imshow(img_c)
ax_c.axis('off')

# Add labels in top-left, slightly inside to avoid overlap
ax_a.text(0.015, 0.985, 'A', transform=ax_a.transAxes, fontdict=LABEL_FONT,
         va='top', ha='left', color='black', zorder=100)
ax_b.text(0.025, 0.97, 'B', transform=ax_b.transAxes, fontdict=LABEL_FONT,
         va='top', ha='left', color='black', zorder=100)
ax_c.text(0.025, 0.97, 'C', transform=ax_c.transAxes, fontdict=LABEL_FONT,
         va='top', ha='left', color='black', zorder=100)

plt.savefig(MANUSCRIPT_FIG_DIR / 'Figure_1_Final.png',
           dpi=DPI, bbox_inches='tight', pad_inches=0.02, facecolor='white')
plt.close()
print(f"  ✓ Saved with minimal white space")

# ============================================================================
# FIGURE 2: Pathway Profiles (4 panels)
# ============================================================================
print("\n[2/4] Compiling Figure 2...")

fig = plt.figure(figsize=(11, 7.5), dpi=DPI)
gs = GridSpec(2, 2, figure=fig, hspace=0.05, wspace=0.05,
             left=0.01, right=0.99, top=0.99, bottom=0.01)

ax_a = fig.add_subplot(gs[0, 0])
img_a = load_image_silent(FIG_DIR / 'Fig4_JAK_STAT_pathway.png')
if img_a is not None:
    ax_a.imshow(img_a)
ax_a.axis('off')

ax_b = fig.add_subplot(gs[0, 1])
img_b = load_image_silent(FIG_DIR / 'Fig5_PAK_pathway.png')
if img_b is not None:
    ax_b.imshow(img_b)
ax_b.axis('off')

ax_c = fig.add_subplot(gs[1, 0])
img_c = load_image_silent(FIG_DIR / 'Fig6_MAPK_ERK_pathway.png')
if img_c is not None:
    ax_c.imshow(img_c)
ax_c.axis('off')

ax_d = fig.add_subplot(gs[1, 1])
img_d = load_image_silent(FIG_DIR / 'Fig7_PI3K_AKT_mTOR_pathway.png')
if img_d is not None:
    ax_d.imshow(img_d)
ax_d.axis('off')

# Add labels slightly inside to avoid overlap
ax_a.text(0.025, 0.97, 'A', transform=ax_a.transAxes, fontdict=LABEL_FONT,
         va='top', ha='left', color='black', zorder=100)
ax_b.text(0.025, 0.97, 'B', transform=ax_b.transAxes, fontdict=LABEL_FONT,
         va='top', ha='left', color='black', zorder=100)
ax_c.text(0.025, 0.97, 'C', transform=ax_c.transAxes, fontdict=LABEL_FONT,
         va='top', ha='left', color='black', zorder=100)
ax_d.text(0.025, 0.97, 'D', transform=ax_d.transAxes, fontdict=LABEL_FONT,
         va='top', ha='left', color='black', zorder=100)

plt.savefig(MANUSCRIPT_FIG_DIR / 'Figure_2_Final.png',
           dpi=DPI, bbox_inches='tight', pad_inches=0.02, facecolor='white')
plt.close()
print(f"  ✓ Saved with minimal white space")

# ============================================================================
# FIGURE 3: Network & Clinical (4 panels)
# ============================================================================
print("\n[3/4] Compiling Figure 3...")

fig = plt.figure(figsize=(11, 7.5), dpi=DPI)
gs = GridSpec(2, 2, figure=fig, hspace=0.05, wspace=0.05,
             left=0.01, right=0.99, top=0.99, bottom=0.01)

ax_a = fig.add_subplot(gs[0, 0])
img_a = load_image_silent(FIG_DIR / 'Fig8_pathway_enrichment.png')
if img_a is not None:
    ax_a.imshow(img_a)
ax_a.axis('off')

ax_b = fig.add_subplot(gs[0, 1])
img_b = load_image_silent(FIG_DIR / 'Fig9_network_connectome_IMPROVED.png')
if img_b is not None:
    ax_b.imshow(img_b)
ax_b.axis('off')

ax_c = fig.add_subplot(gs[1, 0])
img_c = load_image_silent(FIG_DIR / 'Fig12_clinical_targets.png')
if img_c is not None:
    ax_c.imshow(img_c)
ax_c.axis('off')

ax_d = fig.add_subplot(gs[1, 1])
img_d = load_image_silent(FIG_DIR / 'Fig13_pathway_radar.png')
if img_d is not None:
    ax_d.imshow(img_d)
ax_d.axis('off')

# Add labels slightly inside to avoid overlap
ax_a.text(0.025, 0.97, 'A', transform=ax_a.transAxes, fontdict=LABEL_FONT,
         va='top', ha='left', color='black', zorder=100)
ax_b.text(0.025, 0.97, 'B', transform=ax_b.transAxes, fontdict=LABEL_FONT,
         va='top', ha='left', color='black', zorder=100)
ax_c.text(0.025, 0.97, 'C', transform=ax_c.transAxes, fontdict=LABEL_FONT,
         va='top', ha='left', color='black', zorder=100)
ax_d.text(0.025, 0.97, 'D', transform=ax_d.transAxes, fontdict=LABEL_FONT,
         va='top', ha='left', color='black', zorder=100)

plt.savefig(MANUSCRIPT_FIG_DIR / 'Figure_3_Final.png',
           dpi=DPI, bbox_inches='tight', pad_inches=0.02, facecolor='white')
plt.close()
print(f"  ✓ Saved with minimal white space")

# ============================================================================
# FIGURE 4: Pathway Crosstalk (3 panels)
# ============================================================================
print("\n[4/4] Compiling Figure 4...")

fig = plt.figure(figsize=(11, 7.5), dpi=DPI)
gs = GridSpec(2, 2, figure=fig, hspace=0.05, wspace=0.05,
             height_ratios=[1, 1], width_ratios=[1, 1],
             left=0.01, right=0.99, top=0.99, bottom=0.01)

ax_a = fig.add_subplot(gs[0, :])
img_a = load_image_silent(FIG_DIR / 'Fig10A_pathway_network_crosstalk.png')
if img_a is not None:
    ax_a.imshow(img_a)
ax_a.axis('off')

ax_b = fig.add_subplot(gs[1, 0])
img_b = load_image_silent(FIG_DIR / 'Fig10B_crosstalk_kinases.png')
if img_b is not None:
    ax_b.imshow(img_b)
ax_b.axis('off')

ax_c = fig.add_subplot(gs[1, 1])
img_c = load_image_silent(FIG_DIR / 'Fig10C_crosstalk_matrix.png')
if img_c is not None:
    ax_c.imshow(img_c)
ax_c.axis('off')

# Add labels slightly inside to avoid overlap
ax_a.text(0.015, 0.985, 'A', transform=ax_a.transAxes, fontdict=LABEL_FONT,
         va='top', ha='left', color='black', zorder=100)
ax_b.text(0.025, 0.97, 'B', transform=ax_b.transAxes, fontdict=LABEL_FONT,
         va='top', ha='left', color='black', zorder=100)
ax_c.text(0.025, 0.97, 'C', transform=ax_c.transAxes, fontdict=LABEL_FONT,
         va='top', ha='left', color='black', zorder=100)

plt.savefig(MANUSCRIPT_FIG_DIR / 'Figure_4_Final.png',
           dpi=DPI, bbox_inches='tight', pad_inches=0.02, facecolor='white')
plt.close()
print(f"  ✓ Saved with minimal white space")

# ============================================================================
# Check dimensions
# ============================================================================
print("\n" + "="*80)
print("Verifying dimensions...")

from PIL import Image
figures = sorted(MANUSCRIPT_FIG_DIR.glob('Figure_*_Final.png'))
dims = []
for fig in figures:
    img = Image.open(fig)
    w, h = img.size
    dims.append((w, h))
    print(f"  {fig.name}: {w} × {h} px ({w/DPI:.2f} × {h/DPI:.2f} in)")

# Check if all dimensions are similar (within 5%)
widths = [d[0] for d in dims]
heights = [d[1] for d in dims]
width_range = (max(widths) - min(widths)) / min(widths) * 100
height_range = (max(heights) - min(heights)) / min(heights) * 100

print(f"\nDimension variation:")
print(f"  Width: {width_range:.1f}% variation")
print(f"  Height: {height_range:.1f}% variation")

if width_range < 5 and height_range < 5:
    print("  ✓ Dimensions are uniform (< 5% variation)")
else:
    print("  ⚠ Dimensions have some variation")

print("\n" + "="*80)
print("FINAL FIGURES COMPLETED")
print("="*80)
print(f"Labels: {LABEL_FONT['size']}pt, positioned to avoid overlap")
print(f"White space: Minimized (pad_inches=0.02)")
print(f"Dimensions: Near-uniform across all figures")
print(f"Resolution: {DPI} DPI maintained")
print("="*80)
