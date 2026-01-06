#!/usr/bin/env python3
"""
CDC42 Structural Analysis: Isoform C-Terminal Variation

Comparing:
- P60953 (Canonical/Placental): ...YVECSALTQK...PEPKKSRRCVLL (CAAX = CVLL)
- P60953-1 (Isoform-1/Brain): ...YVECSALTQR...PETQPKRKCCIF (CAAX = CCIF)

Key structural differences:
1. Position 163: K→R (charge preserved, but different geometry)
2. C-terminal prenylation: CVLL (geranylgeranyl) vs CCIF (likely farnesyl)
3. Polybasic region: Different lysine/arginine patterns

Implications for drug sensitivity and membrane localization.
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch, Circle
from matplotlib.lines import Line2D
from pathlib import Path

OUTPUT_DIR = Path('/mnt/storage_4t/pxdo35699_SPS_deep_2025/Visualization_30112025/09_validation_comparison')

# Full sequences from UniProt
CANONICAL_SEQ = """MQTIKCVVVGDGAVGKTCLLISYTTNKFPSEYVPTVFDNYAVTVMIGGEPYTLGLFDTAG
QEDYDRLRPLSYPQTDVFLVCFSVVSPSSFENVKEKWVPEITHHCPKTPFLLVGTQIDLR
DDPSTIEKLAKNKQKPITPETAEKLARDLKAVKYVECSALTQKGLKNVFDEAILAALEPPEPKKSRRCVLL"""

ISOFORM1_SEQ = """MQTIKCVVVGDGAVGKTCLLISYTTNKFPSEYVPTVFDNYAVTVMIGGEPYTLGLFDTAG
QEDYDRLRPLSYPQTDVFLVCFSVVSPSSFENVKEKWVPEITHHCPKTPFLLVGTQIDLR
DDPSTIEKLAKNKQKPITPETAEKLARDLKAVKYVECSALTQRGLKNVFDEAILAALEPPETQPKRKCCIF"""

# Clean sequences
canonical = CANONICAL_SEQ.replace('\n', '')
isoform1 = ISOFORM1_SEQ.replace('\n', '')

def find_differences(seq1, seq2):
    """Find positions where sequences differ."""
    diffs = []
    for i, (a, b) in enumerate(zip(seq1, seq2)):
        if a != b:
            diffs.append((i+1, a, b))  # 1-indexed
    return diffs

def create_structural_figure():
    """Create comprehensive structural comparison figure."""

    fig = plt.figure(figsize=(16, 12))

    # Layout: 2 rows, 2 columns
    # Top: Sequence alignment with differences highlighted
    # Bottom left: Domain diagram
    # Bottom right: CAAX box comparison

    # === Panel A: Sequence Alignment ===
    ax1 = fig.add_subplot(2, 1, 1)
    ax1.set_xlim(0, 200)
    ax1.set_ylim(0, 10)
    ax1.axis('off')

    # Title
    ax1.text(100, 9.5, 'A. CDC42 Isoform Sequence Comparison', fontsize=14,
             fontweight='bold', ha='center')

    # Show C-terminal region (residues 160-191)
    start = 159  # 0-indexed
    canonical_cterm = canonical[start:]
    isoform1_cterm = isoform1[start:]

    ax1.text(5, 8, f'C-terminal region (residues {start+1}-{len(canonical)}):',
             fontsize=11, fontweight='bold')

    # Display sequences with highlighting
    y_can = 6.5
    y_iso = 5.0

    ax1.text(5, y_can + 0.8, 'Canonical (P60953):', fontsize=10, fontweight='bold', color='#377EB8')
    ax1.text(5, y_iso + 0.8, 'Isoform-1 (P60953-1):', fontsize=10, fontweight='bold', color='#E41A1C')

    # Character-by-character display
    x_start = 40
    char_width = 4.5

    for i, (c1, c2) in enumerate(zip(canonical_cterm, isoform1_cterm)):
        x = x_start + i * char_width

        if c1 != c2:
            # Highlight differences
            ax1.add_patch(Rectangle((x-1.5, y_can-0.3), 3, 1.2,
                                    facecolor='yellow', edgecolor='orange', linewidth=2))
            ax1.add_patch(Rectangle((x-1.5, y_iso-0.3), 3, 1.2,
                                    facecolor='yellow', edgecolor='orange', linewidth=2))
            ax1.text(x, y_can, c1, fontsize=11, ha='center', fontweight='bold', color='#377EB8')
            ax1.text(x, y_iso, c2, fontsize=11, ha='center', fontweight='bold', color='#E41A1C')
        else:
            ax1.text(x, y_can, c1, fontsize=10, ha='center', color='gray')
            ax1.text(x, y_iso, c2, fontsize=10, ha='center', color='gray')

    # Position labels
    for i in range(0, len(canonical_cterm), 5):
        x = x_start + i * char_width
        ax1.text(x, y_can + 1.5, str(start + 1 + i), fontsize=8, ha='center', color='gray')

    # Key differences annotation
    ax1.text(5, 3.5, 'Key Differences:', fontsize=11, fontweight='bold')
    ax1.text(10, 2.8, '• Position 163: K→R (trypsin cleavage site change)', fontsize=10)
    ax1.text(10, 2.1, '• Positions 182-191: C-terminal prenylation region diverges', fontsize=10)
    ax1.text(10, 1.4, '• CAAX box: CVLL (canonical) vs CCIF (isoform-1)', fontsize=10)

    # === Panel B: Domain Diagram ===
    ax2 = fig.add_subplot(2, 2, 3)
    ax2.set_xlim(0, 200)
    ax2.set_ylim(0, 10)
    ax2.axis('off')

    ax2.text(100, 9.5, 'B. CDC42 Domain Architecture', fontsize=14,
             fontweight='bold', ha='center')

    # Draw protein bar
    y_bar = 6
    bar_height = 1.5

    # GTPase domain (1-178)
    ax2.add_patch(FancyBboxPatch((10, y_bar), 160, bar_height,
                                  boxstyle="round,pad=0.02",
                                  facecolor='#3498db', edgecolor='black', linewidth=2))
    ax2.text(90, y_bar + 0.75, 'Rho GTPase Domain (1-178)', fontsize=10,
             ha='center', va='center', color='white', fontweight='bold')

    # Effector region (32-40)
    ax2.add_patch(Rectangle((38, y_bar + 0.2), 15, bar_height - 0.4,
                            facecolor='#e74c3c', edgecolor='darkred', linewidth=1))
    ax2.text(45.5, y_bar - 0.5, 'Switch I\n(Effector)', fontsize=8, ha='center', color='#e74c3c')

    # C-terminal hypervariable region
    ax2.add_patch(FancyBboxPatch((170, y_bar), 25, bar_height,
                                  boxstyle="round,pad=0.02",
                                  facecolor='#f39c12', edgecolor='black', linewidth=2))
    ax2.text(182.5, y_bar + 0.75, 'HVR', fontsize=9,
             ha='center', va='center', fontweight='bold')

    # CAAX box
    ax2.add_patch(Rectangle((185, y_bar), 10, bar_height,
                            facecolor='#9b59b6', edgecolor='black', linewidth=2))
    ax2.text(190, y_bar - 0.5, 'CAAX', fontsize=8, ha='center', color='#9b59b6', fontweight='bold')

    # Position markers
    for pos, label in [(1, 'N'), (163, 'K/R'), (178, ''), (188, 'C'), (191, 'C')]:
        x = 10 + (pos / 191) * 185
        ax2.plot([x, x], [y_bar + bar_height, y_bar + bar_height + 0.3], 'k-', linewidth=1)
        ax2.text(x, y_bar + bar_height + 0.5, str(pos), fontsize=8, ha='center')

    # Legend
    ax2.text(10, 3.5, 'Regions:', fontsize=10, fontweight='bold')
    legend_items = [
        ('#3498db', 'Rho GTPase domain'),
        ('#e74c3c', 'Switch I (effector binding)'),
        ('#f39c12', 'Hypervariable region (HVR)'),
        ('#9b59b6', 'CAAX prenylation motif'),
    ]
    for i, (color, label) in enumerate(legend_items):
        ax2.add_patch(Rectangle((15, 2.8 - i*0.7), 8, 0.5, facecolor=color, edgecolor='black'))
        ax2.text(25, 2.9 - i*0.7, label, fontsize=9, va='center')

    # === Panel C: CAAX Box and Prenylation ===
    ax3 = fig.add_subplot(2, 2, 4)
    ax3.set_xlim(0, 10)
    ax3.set_ylim(0, 10)
    ax3.axis('off')

    ax3.text(5, 9.5, 'C. CAAX Box and Prenylation', fontsize=14,
             fontweight='bold', ha='center')

    # Canonical CAAX
    ax3.text(5, 8.2, 'Canonical (P60953):', fontsize=11, fontweight='bold', color='#377EB8')
    ax3.text(5, 7.5, 'C-V-L-L', fontsize=14, ha='center', fontweight='bold',
             family='monospace', color='#377EB8')
    ax3.text(5, 6.8, '↓', fontsize=12, ha='center')
    ax3.text(5, 6.3, 'Geranylgeranyl transferase I (GGTase-I)', fontsize=10, ha='center')
    ax3.text(5, 5.8, '→ C20 lipid anchor', fontsize=10, ha='center', style='italic')

    # Isoform CAAX
    ax3.text(5, 4.8, 'Isoform-1 (P60953-1):', fontsize=11, fontweight='bold', color='#E41A1C')
    ax3.text(5, 4.1, 'C-C-I-F', fontsize=14, ha='center', fontweight='bold',
             family='monospace', color='#E41A1C')
    ax3.text(5, 3.4, '↓', fontsize=12, ha='center')
    ax3.text(5, 2.9, 'Farnesyl transferase (FTase)', fontsize=10, ha='center')
    ax3.text(5, 2.4, '→ C15 lipid anchor', fontsize=10, ha='center', style='italic')

    # Implications box
    ax3.add_patch(FancyBboxPatch((0.5, 0.3), 9, 1.8,
                                  boxstyle="round,pad=0.1",
                                  facecolor='lightyellow', edgecolor='orange', linewidth=2))
    ax3.text(5, 1.5, 'Drug Sensitivity Hypothesis:', fontsize=10, fontweight='bold', ha='center')
    ax3.text(5, 0.9, 'Different lipid anchors → Different membrane\nmicrodomain localization → Differential drug access',
             fontsize=9, ha='center', va='center')

    plt.tight_layout()

    output_path = OUTPUT_DIR / 'fig_9_9_cdc42_structural_analysis.png'
    fig.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()

    return output_path

def main():
    print("=" * 70)
    print("  CDC42 STRUCTURAL ANALYSIS")
    print("  Isoform C-Terminal Variation and Drug Sensitivity")
    print("=" * 70)

    # Find all differences
    diffs = find_differences(canonical, isoform1)

    print("\n  === SEQUENCE DIFFERENCES ===")
    print(f"  Total length: Canonical={len(canonical)}, Isoform-1={len(isoform1)}")
    print(f"  Number of differences: {len(diffs)}")
    print("\n  Position-by-position differences:")
    for pos, can_aa, iso_aa in diffs:
        print(f"    Position {pos}: {can_aa} → {iso_aa}")

    print("\n  === C-TERMINAL ANALYSIS ===")
    print(f"  Canonical C-terminus: ...{canonical[-20:]}")
    print(f"  Isoform-1 C-terminus: ...{isoform1[-20:]}")

    print("\n  === CAAX BOX PRENYLATION ===")
    print("  Canonical: CVLL → Geranylgeranylation (C20 lipid)")
    print("    - Enzyme: GGTase-I")
    print("    - More hydrophobic anchor")
    print("    - Stable membrane association")
    print("")
    print("  Isoform-1: CCIF → Likely Farnesylation (C15 lipid)")
    print("    - Enzyme: FTase (based on -IF terminal)")
    print("    - Shorter lipid anchor")
    print("    - Different membrane microdomain targeting")

    print("\n  === DRUG SENSITIVITY HYPOTHESIS ===")
    print("  1. Different prenylation = Different membrane localization")
    print("     - GG (C20) anchors to ordered membrane domains (rafts)")
    print("     - Farnesyl (C15) may localize to disordered regions")
    print("")
    print("  2. IQDMA mechanism possibilities:")
    print("     a) If IQDMA targets membrane-associated CDC42:")
    print("        → Isoform-1 in different domains may be more accessible")
    print("     b) If IQDMA interferes with prenylation:")
    print("        → Different enzymes (GGTase vs FTase) = different sensitivity")
    print("     c) If IQDMA triggers degradation:")
    print("        → Different C-terminal signals may affect ubiquitination")

    print("\n  === POLYBASIC REGION ===")
    print("  Canonical: ...PEPKKSRR... (K-K-S-R-R)")
    print("  Isoform-1: ...PETQPKRK... (P-K-R-K)")
    print("  → Different charge distribution near membrane")
    print("  → May affect electrostatic membrane interactions")

    print("\n  === CREATING FIGURE ===")
    output_path = create_structural_figure()
    print(f"  Saved: {output_path.name}")

    print("\n  === CONCLUSION FOR MANUSCRIPT ===")
    print("  The CDC42 isoforms differ at:")
    print("  1. Position 163 (K→R): Changes trypsin cleavage, affects peptide detection")
    print("  2. C-terminal 10 residues: Different prenylation & membrane targeting")
    print("")
    print("  Biological implication:")
    print("  The 'RESCUE' effect in canonical CDC42 may reflect:")
    print("  - Geranylgeranylation providing more stable membrane anchoring")
    print("  - Protected localization in lipid rafts")
    print("  - Access to rescue pathways (e.g., GDI cycling)")
    print("")
    print("  The isoform-1 'CRASH' (if validated) could reflect:")
    print("  - Farnesylated form more drug-accessible")
    print("  - Less stable membrane association")
    print("  - Lack of protective compartmentalization")

    print("\n" + "=" * 70)
    print("  COMPLETE")
    print("=" * 70)

if __name__ == '__main__':
    main()
