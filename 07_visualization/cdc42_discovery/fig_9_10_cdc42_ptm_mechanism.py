#!/usr/bin/env python3
"""
Figure 9.10: CDC42 Isoform PTM Switch - Mechanistic Model

Panel A: Structural schematic showing G-domain overlap, C-terminal divergence
Panel B: PTM regulation model (K vs R at position 169)
Panel C: Sequence alignment with PTM site annotations

Key literature support:
- Oberoi-Khanuja et al. (2017) Cell Death & Disease: XIAP ubiquitinates CDC42 at K166
- Mutation K166A enhances protein stability

Our hypothesis: K169 (SALTQK) in canonical can be modified (Ub/SUMO)
             R169 (SALTQR) in isoform-1 cannot be modified → no rescue
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch, Circle, FancyArrowPatch, Ellipse
from matplotlib.patches import ConnectionPatch, Polygon
import matplotlib.patches as mpatches
from pathlib import Path

OUTPUT_DIR = Path('/mnt/storage_4t/pxdo35699_SPS_deep_2025/Visualization_30112025/09_validation_comparison')


def create_figure():
    """Create comprehensive PTM mechanism figure."""

    fig = plt.figure(figsize=(16, 14))

    # === PANEL A: Structural Schematic ===
    ax1 = fig.add_subplot(2, 2, 1)
    ax1.set_xlim(0, 10)
    ax1.set_ylim(0, 10)
    ax1.axis('off')

    ax1.text(5, 9.7, 'A. CDC42 Isoform Structure Comparison', fontsize=13,
             fontweight='bold', ha='center')

    # Draw G-domain (shared)
    gdomain = Ellipse((3.5, 5.5), 4, 3.5, facecolor='#e8e8e8', edgecolor='black', linewidth=2)
    ax1.add_patch(gdomain)
    ax1.text(3.5, 5.5, 'G-Domain\n(Identical)\n1-160', fontsize=10, ha='center', va='center', fontweight='bold')

    # Canonical C-terminus (blue, going up-right)
    ax1.annotate('', xy=(7.5, 7.5), xytext=(5.5, 6),
                arrowprops=dict(arrowstyle='->', color='#377EB8', lw=4))
    ax1.text(7.8, 7.8, 'Canonical\nC-terminus', fontsize=10, color='#377EB8', fontweight='bold')
    ax1.text(8.5, 6.8, 'SALTQ-K-GLK\nCVLL (GG)', fontsize=9, color='#377EB8', family='monospace')

    # Isoform C-terminus (red, going down-right)
    ax1.annotate('', xy=(7.5, 3.5), xytext=(5.5, 5),
                arrowprops=dict(arrowstyle='->', color='#E41A1C', lw=4))
    ax1.text(7.8, 3.2, 'Isoform-1\nC-terminus', fontsize=10, color='#E41A1C', fontweight='bold')
    ax1.text(8.5, 4.2, 'SALTQ-R-GLK\nCCIF (Farn)', fontsize=9, color='#E41A1C', family='monospace')

    # Fork annotation
    ax1.text(6.2, 5.5, '"Fork"', fontsize=11, style='italic', ha='center')

    # Membrane representation
    ax1.add_patch(Rectangle((0.5, 0.5), 9, 0.8, facecolor='#f5deb3', edgecolor='#8b4513', linewidth=2))
    ax1.text(5, 0.9, 'Plasma Membrane', fontsize=9, ha='center', va='center')

    # Lipid anchors
    ax1.plot([7.5, 7.5], [1.3, 2.5], color='#377EB8', linewidth=3, linestyle='-')
    ax1.plot([7.2, 7.2], [1.3, 2.0], color='#E41A1C', linewidth=3, linestyle='--')
    ax1.text(6.0, 1.8, 'GG (C20)\nstable', fontsize=8, color='#377EB8', ha='right')
    ax1.text(8.0, 1.5, 'Farn (C15)\nweaker', fontsize=8, color='#E41A1C')

    # === PANEL B: PTM Mechanism ===
    ax2 = fig.add_subplot(2, 2, 2)
    ax2.set_xlim(0, 10)
    ax2.set_ylim(0, 10)
    ax2.axis('off')

    ax2.text(5, 9.7, 'B. PTM-Dependent Rescue Mechanism', fontsize=13,
             fontweight='bold', ha='center')

    # Canonical path (left side)
    ax2.text(2.5, 8.5, 'CANONICAL (K169)', fontsize=11, fontweight='bold',
             ha='center', color='#377EB8')

    # Drug stress
    ax2.add_patch(FancyBboxPatch((1, 7), 3, 1, boxstyle="round,pad=0.05",
                                  facecolor='lightyellow', edgecolor='orange', linewidth=2))
    ax2.text(2.5, 7.5, 'Drug Stress', fontsize=10, ha='center', fontweight='bold')

    # Arrow down
    ax2.annotate('', xy=(2.5, 5.8), xytext=(2.5, 7),
                arrowprops=dict(arrowstyle='->', color='black', lw=2))

    # SUMOylation/Stabilization
    ax2.add_patch(FancyBboxPatch((0.8, 4.5), 3.4, 1.2, boxstyle="round,pad=0.05",
                                  facecolor='#90EE90', edgecolor='darkgreen', linewidth=2))
    ax2.text(2.5, 5.3, 'K169 Modified', fontsize=10, ha='center', fontweight='bold', color='darkgreen')
    ax2.text(2.5, 4.8, '(SUMO/deUb)', fontsize=9, ha='center', color='darkgreen')

    # Arrow to rescue
    ax2.annotate('', xy=(2.5, 3.2), xytext=(2.5, 4.5),
                arrowprops=dict(arrowstyle='->', color='darkgreen', lw=2))

    # Rescue outcome
    ax2.add_patch(FancyBboxPatch((0.8, 2), 3.4, 1.1, boxstyle="round,pad=0.05",
                                  facecolor='#377EB8', edgecolor='darkblue', linewidth=2))
    ax2.text(2.5, 2.55, 'STABILIZED', fontsize=11, ha='center', fontweight='bold', color='white')

    # Effect size annotation
    ax2.text(2.5, 1.3, 'g = -0.22 (10µM)', fontsize=10, ha='center',
             fontweight='bold', color='#377EB8')
    ax2.text(2.5, 0.8, '"RESCUE"', fontsize=10, ha='center', style='italic', color='#377EB8')

    # Isoform path (right side)
    ax2.text(7.5, 8.5, 'ISOFORM-1 (R169)', fontsize=11, fontweight='bold',
             ha='center', color='#E41A1C')

    # Drug stress (same)
    ax2.add_patch(FancyBboxPatch((6, 7), 3, 1, boxstyle="round,pad=0.05",
                                  facecolor='lightyellow', edgecolor='orange', linewidth=2))
    ax2.text(7.5, 7.5, 'Drug Stress', fontsize=10, ha='center', fontweight='bold')

    # Arrow down
    ax2.annotate('', xy=(7.5, 5.8), xytext=(7.5, 7),
                arrowprops=dict(arrowstyle='->', color='black', lw=2))

    # No modification possible
    ax2.add_patch(FancyBboxPatch((5.8, 4.5), 3.4, 1.2, boxstyle="round,pad=0.05",
                                  facecolor='#FFB6C1', edgecolor='darkred', linewidth=2))
    ax2.text(7.5, 5.3, 'R169: No PTM', fontsize=10, ha='center', fontweight='bold', color='darkred')
    ax2.text(7.5, 4.8, '(cannot Ub/SUMO)', fontsize=9, ha='center', color='darkred')

    # Arrow to crash
    ax2.annotate('', xy=(7.5, 3.2), xytext=(7.5, 4.5),
                arrowprops=dict(arrowstyle='->', color='darkred', lw=2))

    # Crash outcome
    ax2.add_patch(FancyBboxPatch((5.8, 2), 3.4, 1.1, boxstyle="round,pad=0.05",
                                  facecolor='#E41A1C', edgecolor='darkred', linewidth=2))
    ax2.text(7.5, 2.55, 'DEGRADED', fontsize=11, ha='center', fontweight='bold', color='white')

    # Effect size annotation
    ax2.text(7.5, 1.3, 'g = -4.25 (10µM)*', fontsize=10, ha='center',
             fontweight='bold', color='#E41A1C')
    ax2.text(7.5, 0.8, '"CRASH"', fontsize=10, ha='center', style='italic', color='#E41A1C')
    ax2.text(7.5, 0.3, '*based on shared peptides', fontsize=8, ha='center', color='gray')

    # === PANEL C: Sequence Alignment with PTM Annotations ===
    ax3 = fig.add_subplot(2, 1, 2)
    ax3.set_xlim(0, 100)
    ax3.set_ylim(0, 10)
    ax3.axis('off')

    ax3.text(50, 9.5, 'C. C-Terminal Sequence Alignment with PTM Sites', fontsize=13,
             fontweight='bold', ha='center')

    # Sequences (C-terminal region)
    canonical_seq = "YVECSALTQKGLKNVFDEAILAALEPPEPKKSRRCVLL"
    isoform_seq =   "YVECSALTQRGLKNVFDEAILAALEPPETQPKRKCCIF"

    # Starting position
    start_pos = 160
    x_start = 5
    char_width = 2.3

    # Draw position markers
    y_pos = 8.5
    for i in range(0, len(canonical_seq), 5):
        ax3.text(x_start + i * char_width, y_pos, str(start_pos + i), fontsize=8,
                ha='center', color='gray')

    # Draw canonical sequence
    y_can = 7.2
    ax3.text(2, y_can, 'Canonical:', fontsize=10, fontweight='bold', color='#377EB8', ha='right')

    for i, aa in enumerate(canonical_seq):
        x = x_start + i * char_width
        # Highlight K169 (position 9 in this string)
        if i == 9:  # SALTQ-K
            ax3.add_patch(Rectangle((x-1, y_can-0.4), 2, 0.9,
                                    facecolor='#90EE90', edgecolor='darkgreen', linewidth=2))
            ax3.text(x, y_can, aa, fontsize=11, ha='center', fontweight='bold', color='darkgreen')
        elif aa == 'K':  # Other lysines
            ax3.add_patch(Circle((x, y_can+0.1), 0.6, facecolor='lightyellow', edgecolor='orange'))
            ax3.text(x, y_can, aa, fontsize=10, ha='center', fontweight='bold', color='darkorange')
        else:
            ax3.text(x, y_can, aa, fontsize=10, ha='center', color='#377EB8')

    # Draw isoform sequence
    y_iso = 5.8
    ax3.text(2, y_iso, 'Isoform-1:', fontsize=10, fontweight='bold', color='#E41A1C', ha='right')

    for i, aa in enumerate(isoform_seq):
        x = x_start + i * char_width
        # Highlight R169 (position 9)
        if i == 9:  # SALTQ-R
            ax3.add_patch(Rectangle((x-1, y_iso-0.4), 2, 0.9,
                                    facecolor='#FFB6C1', edgecolor='darkred', linewidth=2))
            ax3.text(x, y_iso, aa, fontsize=11, ha='center', fontweight='bold', color='darkred')
        elif canonical_seq[i] != aa:  # Other differences
            ax3.add_patch(Rectangle((x-0.8, y_iso-0.3), 1.6, 0.7,
                                    facecolor='lightyellow', edgecolor='orange', linewidth=1))
            ax3.text(x, y_iso, aa, fontsize=10, ha='center', fontweight='bold', color='#E41A1C')
        else:
            ax3.text(x, y_iso, aa, fontsize=10, ha='center', color='#E41A1C')

    # PTM annotations
    ax3.text(x_start + 9 * char_width, 4.5, '↑', fontsize=14, ha='center', fontweight='bold')
    ax3.text(x_start + 9 * char_width, 4.0, 'K→R\nPTM Switch', fontsize=9, ha='center', fontweight='bold')

    # XIAP annotation (K166 from literature)
    ax3.plot([x_start + 6*char_width, x_start + 12*char_width], [6.9, 6.9], 'k-', linewidth=1)
    ax3.text(x_start + 9*char_width, 6.6, 'XIAP target region (K166)', fontsize=9,
             ha='center', style='italic')

    # CAAX box annotation
    ax3.add_patch(Rectangle((x_start + 35*char_width - 1, y_can-0.35), 8, 0.8,
                            facecolor='none', edgecolor='#9b59b6', linewidth=2, linestyle='--'))
    ax3.add_patch(Rectangle((x_start + 35*char_width - 1, y_iso-0.35), 8, 0.8,
                            facecolor='none', edgecolor='#9b59b6', linewidth=2, linestyle='--'))
    ax3.text(x_start + 37*char_width, 4.8, 'CAAX Box', fontsize=9, ha='center', color='#9b59b6')

    # Legend
    ax3.text(5, 2.8, 'Legend:', fontsize=10, fontweight='bold')

    legend_items = [
        ('#90EE90', 'darkgreen', 'K169 - Can be modified (SUMO/deUb) → RESCUE'),
        ('#FFB6C1', 'darkred', 'R169 - Cannot be modified → DEGRADATION'),
        ('lightyellow', 'orange', 'Other lysines (potential Ub sites)'),
    ]

    for i, (fc, ec, label) in enumerate(legend_items):
        ax3.add_patch(Rectangle((5, 2.0 - i*0.6), 1.5, 0.4, facecolor=fc, edgecolor=ec, linewidth=1.5))
        ax3.text(7, 2.15 - i*0.6, label, fontsize=9, va='center')

    # Literature citation
    ax3.text(50, 0.3, 'XIAP ubiquitinates CDC42 at K166 → proteasomal degradation (Oberoi-Khanuja et al., Cell Death Dis. 2017)',
             fontsize=9, ha='center', style='italic', color='gray')

    plt.tight_layout()

    output_path = OUTPUT_DIR / 'fig_9_10_cdc42_ptm_mechanism.png'
    fig.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()

    return output_path


def main():
    print("=" * 70)
    print("  FIGURE 9.10: CDC42 PTM SWITCH MECHANISM")
    print("=" * 70)

    print("\n  Creating figure with three panels:")
    print("    A. Structural schematic (G-domain overlap, C-tail fork)")
    print("    B. PTM-dependent rescue mechanism")
    print("    C. Sequence alignment with PTM annotations")

    output_path = create_figure()
    print(f"\n  Saved: {output_path.name}")

    print("\n  === MECHANISTIC MODEL ===")
    print("  ")
    print("  CANONICAL (K169):              ISOFORM-1 (R169):")
    print("  ─────────────────              ─────────────────")
    print("       Drug Stress                   Drug Stress")
    print("            ↓                             ↓")
    print("     K169 Modified               R169: No PTM site")
    print("    (SUMO/deUb/GDI)             (cannot be modified)")
    print("            ↓                             ↓")
    print("      STABILIZED                     DEGRADED")
    print("     g = -0.22 (✓)              g = -4.25 (⚠️)")
    print("       'RESCUE'                      'CRASH'")
    print("")
    print("  Literature support:")
    print("  • XIAP ubiquitinates CDC42 at K166 (Oberoi-Khanuja et al., 2017)")
    print("  • K166A mutation enhances protein stability")
    print("  • Loss of XIAP → stabilized CDC42 → enhanced metastasis")

    print("\n" + "=" * 70)
    print("  COMPLETE")
    print("=" * 70)


if __name__ == '__main__':
    main()
