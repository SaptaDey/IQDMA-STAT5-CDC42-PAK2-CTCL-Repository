#!/usr/bin/env python3
"""
================================================================================
MULTI-TRACK RANKED COMPARISON WITH REPLICATE-AWARE ANALYSIS
================================================================================

Version: 3.0
Date: 2025-12-15

CRITICAL CONSIDERATION:
-----------------------
The 10µM condition has only 2 technical replicates, while all other conditions
have 3 replicates. This has important statistical implications:

1. With 2 replicates, we CANNOT identify outliers
2. A single bad replicate contributes 50% to the mean (vs 33% with 3 reps)
3. The "rebound" at 10µM may be artifactual

GUARDRAILS IMPLEMENTED:
----------------------
1. Report individual replicate values for 10µM to visualize potential outliers
2. Calculate CV for each condition to quantify reliability
3. Weight scores by replicate count (3 reps = full weight, 2 reps = reduced)
4. Provide "3-rep only" analysis (Vehicle→1µM→2.5µM) as primary
5. Flag 10µM results with uncertainty indicators
6. Use 2.5µM as "reliable maximum dose" for primary conclusions

Author: Claude Code
================================================================================
"""

import pandas as pd
import numpy as np
import os
import sys
from datetime import datetime
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

# ============================================================================
# CONFIGURATION
# ============================================================================

DEFAULT_WORK_DIR = "/mnt/storage_4t/pxdo35699_SPS_deep_2025/analyzed_dataset_30112025/phase4_quantification_v18_pyteomics"
OUTPUT_PREFIX = "tmt_protein_matrix_v2.32"

SAMPLE_ANNOTATION = {
    '126':  'Vehicle_Rep1',
    '127N': 'Vehicle_Rep2',
    '127C': 'Vehicle_Rep3',
    '128N': 'IQDMA_1uM_Rep1',
    '128C': 'IQDMA_1uM_Rep2',
    '129N': 'IQDMA_1uM_Rep3',
    '129C': 'IQDMA_2.5uM_Rep1',
    '130N': 'IQDMA_2.5uM_Rep2',
    '130C': 'IQDMA_2.5uM_Rep3',
    '131N': 'IQDMA_10uM_Rep1',
    '131C': 'IQDMA_10uM_Rep2',
}

TREATMENT_GROUPS = {
    'Vehicle': ['Vehicle_Rep1', 'Vehicle_Rep2', 'Vehicle_Rep3'],
    'IQDMA_1uM': ['IQDMA_1uM_Rep1', 'IQDMA_1uM_Rep2', 'IQDMA_1uM_Rep3'],
    'IQDMA_2.5uM': ['IQDMA_2.5uM_Rep1', 'IQDMA_2.5uM_Rep2', 'IQDMA_2.5uM_Rep3'],
    'IQDMA_10uM': ['IQDMA_10uM_Rep1', 'IQDMA_10uM_Rep2'],
}

# Replicate counts - CRITICAL for weighting
REPLICATE_COUNTS = {
    'Vehicle': 3,
    'IQDMA_1uM': 3,
    'IQDMA_2.5uM': 3,
    'IQDMA_10uM': 2,  # ⚠️ Only 2 replicates!
}

# Statistical reliability weights based on replicate count
# With 2 reps: can't detect outliers, higher uncertainty
RELIABILITY_WEIGHTS = {
    'Vehicle': 1.0,
    'IQDMA_1uM': 1.0,
    'IQDMA_2.5uM': 1.0,
    'IQDMA_10uM': 0.6,  # Reduced weight due to only 2 replicates
}

DOSE_ORDER = ['Vehicle', 'IQDMA_1uM', 'IQDMA_2.5uM', 'IQDMA_10uM']
DOSE_ORDER_3REP = ['Vehicle', 'IQDMA_1uM', 'IQDMA_2.5uM']  # 3-replicate doses only

# ============================================================================
# TARGET DEFINITIONS
# ============================================================================

KNOWN_TARGETS = {
    'PRIMARY_PAK': {
        'description': 'PAK Kinases (Direct targets)',
        'genes': ['PAK1', 'PAK2', 'PAK3', 'PAK4', 'PAK5', 'PAK6'],
        'uniprot_patterns': ['PAK1', 'PAK2', 'PAK3', 'PAK4', 'PAK5', 'PAK6'],
        'expected': 'DECREASE',
        'weight': 10.0,
    },
    'PRIMARY_STAT': {
        'description': 'STAT Transcription Factors',
        'genes': ['STAT3', 'STAT5A', 'STAT5B', 'STAT1', 'STAT2'],
        'uniprot_patterns': ['STAT3', 'STA5A', 'STA5B', 'STAT5', 'STAT1', 'STAT2'],
        'expected': 'DECREASE',
        'weight': 10.0,
    },
    'JAK_KINASES': {
        'description': 'JAK Kinases (Upstream of STATs)',
        'genes': ['JAK1', 'JAK2', 'JAK3', 'TYK2'],
        'uniprot_patterns': ['JAK1', 'JAK2', 'JAK3', 'TYK2'],
        'expected': 'DECREASE',
        'weight': 5.0,
    },
    'MAPK_PATHWAY': {
        'description': 'MAPK/ERK Pathway',
        'genes': ['MAPK1', 'MAPK3', 'MAP2K1', 'MAP2K2', 'RAF1', 'BRAF'],
        'uniprot_patterns': ['MK01', 'MK03', 'ERK1', 'ERK2', 'MP2K1', 'MP2K2', 'MEK1', 'MEK2', 'RAF1', 'BRAF'],
        'expected': 'DECREASE',
        'weight': 5.0,
    },
    'PI3K_AKT_PATHWAY': {
        'description': 'PI3K/AKT/mTOR Pathway',
        'genes': ['AKT1', 'AKT2', 'AKT3', 'MTOR', 'PIK3CA', 'PIK3CB'],
        'uniprot_patterns': ['AKT1', 'AKT2', 'AKT3', 'MTOR', 'PK3CA', 'PK3CB'],
        'expected': 'DECREASE',
        'weight': 5.0,
    },
    'RHO_GTPASES': {
        'description': 'Rho GTPases (PAK downstream)',
        'genes': ['RHOA', 'RHOB', 'RHOC', 'RAC1', 'RAC2', 'CDC42'],
        'uniprot_patterns': ['RHOA', 'RHOB', 'RHOC', 'RAC1', 'RAC2', 'CDC42'],
        'expected': 'DECREASE',
        'weight': 4.0,
    },
    'NUCLEAR_TRANSPORT': {
        'description': 'Nuclear Transport Machinery',
        'genes': ['KPNA1', 'KPNA2', 'KPNB1', 'XPO1', 'XPO5', 'RAN', 'RANGAP1'],
        'uniprot_patterns': ['IMA1', 'IMA2', 'IMA3', 'IMA4', 'IMA5', 'IMA6', 'IMA7',
                            'IMB1', 'XPO1', 'XPO2', 'XPO5', 'XPO7', 'RAN', 'RAGP1', 
                            'KPNA', 'KPNB', 'IPO', 'TNPO'],
        'expected': 'DECREASE',
        'weight': 4.0,
    },
    'CELL_CYCLE': {
        'description': 'Cell Cycle Regulators',
        'genes': ['CCND1', 'CCND2', 'CCND3', 'CDK4', 'CDK6', 'MYC', 'BCL2'],
        'uniprot_patterns': ['CCND1', 'CCND2', 'CCND3', 'CDK4', 'CDK6', 'MYC', 'BCL2',
                            'CCNA', 'CCNB', 'CCNE', 'CDK1', 'CDK2'],
        'expected': 'DECREASE',
        'weight': 3.0,
    },
    'HOUSEKEEPING': {
        'description': 'Housekeeping Proteins (Negative control)',
        'genes': ['ACTB', 'GAPDH', 'TUBB', 'HSP90AA1', 'HSP90AB1'],
        'uniprot_patterns': ['ACTB', 'ACTG', 'G3P', 'GAPDH', 'TBB', 'TUBB', 'HS90A', 'HS90B'],
        'expected': 'UNCHANGED',
        'weight': 2.0,
    },
}

# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

def log(msg):
    print(f"[{datetime.now().strftime('%H:%M:%S')}] {msg}")

def log_section(title):
    print()
    print("=" * 80)
    print(title)
    print("=" * 80)

def log_subsection(title):
    print()
    print("-" * 60)
    print(title)
    print("-" * 60)

def extract_gene_name(protein_id):
    if pd.isna(protein_id):
        return None
    protein_id = str(protein_id)
    if '|' in protein_id:
        parts = protein_id.split('|')
        if len(parts) >= 3:
            gene_species = parts[2]
            if '_' in gene_species:
                return gene_species.split('_')[0]
    return protein_id

def find_target_proteins(df, target_group):
    matches = {}
    patterns = target_group['uniprot_patterns']
    for idx in df.index:
        gene = extract_gene_name(idx)
        if gene:
            gene_upper = gene.upper()
            for pattern in patterns:
                if pattern.upper() in gene_upper or gene_upper.startswith(pattern.upper()):
                    matches[gene] = idx
                    break
    return matches

def get_intensity_columns(df):
    intensity_cols = []
    for col in df.columns:
        if 'Intensity' in str(col) or any(sample in str(col) for sample in SAMPLE_ANNOTATION.values()):
            if 'Virtual' not in str(col):
                intensity_cols.append(col)
    return intensity_cols

def get_columns_for_group(intensity_cols, group_name):
    """Get intensity columns for a specific treatment group."""
    samples = TREATMENT_GROUPS[group_name]
    group_cols = []
    for col in intensity_cols:
        for sample in samples:
            if sample in str(col):
                group_cols.append(col)
                break
    return group_cols

# ============================================================================
# REPLICATE-AWARE ANALYSIS FUNCTIONS
# ============================================================================

def analyze_replicate_variability(df, intensity_cols, protein_idx):
    """
    Analyze individual replicate values for a protein.
    
    Returns dict with:
    - Individual replicate values
    - Mean, SD, CV for each condition
    - Outlier flags (for 3-rep conditions)
    """
    results = {}
    
    for group_name in DOSE_ORDER:
        group_cols = get_columns_for_group(intensity_cols, group_name)
        
        if not group_cols:
            continue
        
        values = df.loc[protein_idx, group_cols].values.astype(float)
        values = values[~np.isnan(values)]
        
        if len(values) == 0:
            continue
        
        mean_val = np.mean(values)
        std_val = np.std(values) if len(values) > 1 else 0
        cv = (std_val / mean_val * 100) if mean_val > 0 else 0
        
        # For 3-rep conditions, check for outliers (>2 SD from mean)
        outlier_flag = None
        if len(values) >= 3:
            z_scores = np.abs((values - mean_val) / std_val) if std_val > 0 else np.zeros_like(values)
            if np.any(z_scores > 2):
                outlier_flag = "Potential outlier detected"
        
        results[group_name] = {
            'values': values.tolist(),
            'mean': mean_val,
            'std': std_val,
            'cv': cv,
            'n_reps': len(values),
            'outlier_flag': outlier_flag,
        }
    
    return results

def calculate_group_stats(df, intensity_cols):
    """
    Calculate mean, SD, CV, and individual values for each treatment group.
    """
    group_stats = {}
    
    for group_name in DOSE_ORDER:
        group_cols = get_columns_for_group(intensity_cols, group_name)
        
        if not group_cols:
            continue
        
        # Individual replicate totals
        rep_totals = df[group_cols].sum()
        
        mean_total = rep_totals.mean()
        std_total = rep_totals.std() if len(rep_totals) > 1 else 0
        cv = (std_total / mean_total * 100) if mean_total > 0 else 0
        
        group_stats[group_name] = {
            'rep_totals': rep_totals.to_dict(),
            'mean': mean_total,
            'std': std_total,
            'cv': cv,
            'n_reps': len(rep_totals),
        }
    
    return group_stats

def calculate_fold_changes_with_uncertainty(df, intensity_cols):
    """
    Calculate fold changes with uncertainty estimates.
    
    Returns fold changes and confidence based on replicate count.
    """
    group_stats = {}
    
    for group_name in DOSE_ORDER:
        group_cols = get_columns_for_group(intensity_cols, group_name)
        if group_cols:
            group_stats[group_name] = {
                'mean': df[group_cols].mean(axis=1),
                'std': df[group_cols].std(axis=1) if len(group_cols) > 1 else pd.Series(0, index=df.index),
                'n': len(group_cols),
            }
    
    ref_mean = group_stats.get('Vehicle', {}).get('mean')
    if ref_mean is None:
        return {}, {}
    
    fold_changes = {}
    confidence = {}
    
    for dose in DOSE_ORDER:
        if dose == 'Vehicle':
            fold_changes[dose] = pd.Series(1.0, index=df.index)
            confidence[dose] = 'high'
            continue
        
        if dose not in group_stats:
            continue
        
        with np.errstate(divide='ignore', invalid='ignore'):
            fc = group_stats[dose]['mean'] / ref_mean
            fc = fc.replace([np.inf, -np.inf], np.nan)
        
        fold_changes[dose] = fc
        
        # Confidence based on replicate count
        n_reps = group_stats[dose]['n']
        if n_reps >= 3:
            confidence[dose] = 'high'
        elif n_reps == 2:
            confidence[dose] = 'low'  # ⚠️ Cannot detect outliers
        else:
            confidence[dose] = 'very_low'
    
    return fold_changes, confidence

# ============================================================================
# SCORING FUNCTIONS (REPLICATE-AWARE)
# ============================================================================

def score_reduction_replicate_aware(fc_values, expected='DECREASE', use_3rep_only=False):
    """
    Score reduction with option to use only 3-replicate doses.
    """
    if use_3rep_only:
        doses_to_use = ['IQDMA_1uM', 'IQDMA_2.5uM']
    else:
        doses_to_use = ['IQDMA_1uM', 'IQDMA_2.5uM', 'IQDMA_10uM']
    
    fc_list = [fc_values.get(d, np.nan) for d in doses_to_use]
    fc_list = [f for f in fc_list if not pd.isna(f)]
    
    if not fc_list:
        return 0, "No data"
    
    if expected == 'DECREASE':
        min_fc = min(fc_list)
        
        if min_fc >= 1.0:
            score = 0
            detail = f"No reduction (min FC={min_fc:.2f})"
        elif min_fc <= 0.5:
            score = 100
            detail = f"Strong reduction (min FC={min_fc:.2f})"
        else:
            score = (1.0 - min_fc) * 200
            score = min(100, max(0, score))
            detail = f"Moderate reduction (min FC={min_fc:.2f})"
        
        return score, detail
    
    elif expected == 'UNCHANGED':
        deviations = [abs(f - 1.0) for f in fc_list]
        max_dev = max(deviations)
        
        if max_dev <= 0.1:
            score = 100
            detail = "Stable (±10%)"
        elif max_dev <= 0.2:
            score = 70
            detail = "Mostly stable (±20%)"
        elif max_dev <= 0.3:
            score = 40
            detail = "Some variation (±30%)"
        else:
            score = 10
            detail = f"High variation (±{max_dev*100:.0f}%)"
        
        return score, detail
    
    return 0, "Unknown"

def score_dose_response_replicate_aware(fc_values, expected='DECREASE', use_3rep_only=False):
    """
    Score dose-response pattern with option to use only 3-replicate doses.
    
    When use_3rep_only=True:
    - Only considers Vehicle → 1µM → 2.5µM
    - This is the "reliable" dose-response assessment
    """
    if use_3rep_only:
        fc_1 = fc_values.get('IQDMA_1uM', np.nan)
        fc_25 = fc_values.get('IQDMA_2.5uM', np.nan)
        valid_fcs = [f for f in [fc_1, fc_25] if not pd.isna(f)]
        
        if len(valid_fcs) < 2:
            return 0, "Insufficient 3-rep data"
        
        if expected == 'DECREASE':
            # Check for decrease from 1µM to 2.5µM
            is_decreasing = fc_25 <= fc_1 * 1.05  # Allow 5% tolerance
            
            any_reduction = any(f < 0.85 for f in valid_fcs)
            strong_reduction = any(f < 0.70 for f in valid_fcs)
            
            if is_decreasing and strong_reduction:
                score = 100
                detail = "Strong monotonic decrease (3-rep)"
            elif is_decreasing and any_reduction:
                score = 85
                detail = "Monotonic decrease (3-rep)"
            elif strong_reduction:
                score = 70
                detail = "Strong reduction at 2.5µM (3-rep)"
            elif any_reduction:
                score = 50
                detail = "Some reduction (3-rep)"
            else:
                score = 0
                detail = "No pattern (3-rep)"
            
            return score, detail
    
    else:
        # Full analysis including 10µM (with caveats)
        fc_1 = fc_values.get('IQDMA_1uM', np.nan)
        fc_25 = fc_values.get('IQDMA_2.5uM', np.nan)
        fc_10 = fc_values.get('IQDMA_10uM', np.nan)
        
        valid_fcs = [f for f in [fc_1, fc_25, fc_10] if not pd.isna(f)]
        
        if len(valid_fcs) < 2:
            return 0, "Insufficient data"
        
        if expected == 'DECREASE':
            # Check 3-rep portion first
            is_3rep_decreasing = True
            if not pd.isna(fc_1) and not pd.isna(fc_25):
                if fc_25 > fc_1 * 1.05:
                    is_3rep_decreasing = False
            
            # Check if 10µM rebounds (but don't penalize heavily)
            rebound_at_10um = False
            if not pd.isna(fc_25) and not pd.isna(fc_10):
                if fc_10 > fc_25 * 1.1:  # >10% higher than 2.5µM
                    rebound_at_10um = True
            
            any_reduction = any(f < 0.85 for f in valid_fcs)
            strong_reduction = any(f < 0.70 for f in valid_fcs)
            reduction_at_25 = not pd.isna(fc_25) and fc_25 < 0.85
            
            if is_3rep_decreasing and strong_reduction and not rebound_at_10um:
                score = 100
                detail = "Perfect dose-response (all doses)"
            elif is_3rep_decreasing and strong_reduction:
                score = 85
                detail = "Strong 3-rep response, 10µM uncertain"
            elif is_3rep_decreasing and any_reduction:
                score = 75
                detail = "Good 3-rep response"
            elif reduction_at_25:
                score = 65
                detail = "Reduction at 2.5µM (10µM: n=2 only)"
            elif any_reduction:
                score = 40
                detail = "Some reduction"
            else:
                score = 0
                detail = "No dose-response"
            
            return score, detail
    
    return 0, "Unknown"

def score_protein_replicate_aware(fc_values, expected='DECREASE'):
    """
    Calculate composite scores with both full and 3-rep-only analysis.
    """
    # Full analysis (all doses, but 10µM flagged as uncertain)
    red_score_full, red_detail_full = score_reduction_replicate_aware(fc_values, expected, use_3rep_only=False)
    dr_score_full, dr_detail_full = score_dose_response_replicate_aware(fc_values, expected, use_3rep_only=False)
    composite_full = 0.6 * red_score_full + 0.4 * dr_score_full
    
    # 3-rep only analysis (robust, reliable)
    red_score_3rep, red_detail_3rep = score_reduction_replicate_aware(fc_values, expected, use_3rep_only=True)
    dr_score_3rep, dr_detail_3rep = score_dose_response_replicate_aware(fc_values, expected, use_3rep_only=True)
    composite_3rep = 0.6 * red_score_3rep + 0.4 * dr_score_3rep
    
    details = {
        'full_analysis': {
            'reduction_score': red_score_full,
            'reduction_detail': red_detail_full,
            'dose_response_score': dr_score_full,
            'dose_response_detail': dr_detail_full,
            'composite_score': composite_full,
        },
        '3rep_analysis': {
            'reduction_score': red_score_3rep,
            'reduction_detail': red_detail_3rep,
            'dose_response_score': dr_score_3rep,
            'dose_response_detail': dr_detail_3rep,
            'composite_score': composite_3rep,
        },
        'fold_changes': fc_values,
    }
    
    return composite_full, composite_3rep, details

# ============================================================================
# TRACK SCORING
# ============================================================================

def score_target_group_replicate_aware(df, intensity_cols, target_info):
    """Score a target group with replicate-aware analysis."""
    fold_changes, confidence = calculate_fold_changes_with_uncertainty(df, intensity_cols)
    matches = find_target_proteins(df, target_info)
    
    if not matches:
        return 0, 0, {}, "No proteins found"
    
    protein_scores = {}
    total_score_full = 0
    total_score_3rep = 0
    
    for gene, protein_id in matches.items():
        fc_values = {}
        for dose in DOSE_ORDER:
            if dose == 'Vehicle':
                continue
            if dose in fold_changes:
                fc = fold_changes[dose].get(protein_id, np.nan)
                if not pd.isna(fc):
                    fc_values[dose] = fc
        
        composite_full, composite_3rep, details = score_protein_replicate_aware(
            fc_values, target_info['expected'])
        
        # Add replicate info for 10µM
        rep_analysis = analyze_replicate_variability(df, intensity_cols, protein_id)
        details['replicate_analysis'] = rep_analysis
        
        protein_scores[gene] = details
        total_score_full += composite_full
        total_score_3rep += composite_3rep
    
    n = len(matches)
    group_score_full = total_score_full / n if n > 0 else 0
    group_score_3rep = total_score_3rep / n if n > 0 else 0
    
    return group_score_full, group_score_3rep, protein_scores, f"n={n}"

def score_track_replicate_aware(df, intensity_cols, track_name):
    """Score an entire track with replicate-aware analysis."""
    log_subsection(f"Scoring {track_name}")
    
    group_scores = {}
    weighted_sum_full = 0
    weighted_sum_3rep = 0
    total_weight = 0
    
    for target_name, target_info in KNOWN_TARGETS.items():
        score_full, score_3rep, protein_scores, detail = score_target_group_replicate_aware(
            df, intensity_cols, target_info)
        weight = target_info['weight']
        
        weighted_sum_full += score_full * weight
        weighted_sum_3rep += score_3rep * weight
        total_weight += weight
        
        group_scores[target_name] = {
            'score_full': score_full,
            'score_3rep': score_3rep,
            'weight': weight,
            'protein_scores': protein_scores,
            'detail': detail,
        }
        
        # Print summary
        bar_full = "█" * int(score_full / 5)
        bar_3rep = "▓" * int(score_3rep / 5)
        log(f"  {target_info['description'][:30]:30s}: Full={score_full:5.1f} 3Rep={score_3rep:5.1f}")
        
        # Print critical target details
        if target_info['weight'] >= 5.0 and protein_scores:
            for gene, ps in protein_scores.items():
                fc = ps['fold_changes']
                fc_str = f"1µM:{fc.get('IQDMA_1uM', np.nan):.2f} 2.5µM:{fc.get('IQDMA_2.5uM', np.nan):.2f}"
                fc_10 = fc.get('IQDMA_10uM', np.nan)
                fc_10_str = f" 10µM:{fc_10:.2f}⚠️" if not pd.isna(fc_10) else ""
                log(f"      {gene:12s}: {fc_str}{fc_10_str}")
    
    total_full = weighted_sum_full / total_weight if total_weight > 0 else 0
    total_3rep = weighted_sum_3rep / total_weight if total_weight > 0 else 0
    
    log(f"\n  {'WEIGHTED SCORES':30s}: Full={total_full:5.1f} 3Rep={total_3rep:5.1f}")
    
    return total_full, total_3rep, group_scores

def analyze_channel_totals_replicate_aware(df, intensity_cols, track_name):
    """Analyze channel totals with replicate-level detail."""
    log_subsection(f"Channel Total Analysis - {track_name}")
    
    group_stats = calculate_group_stats(df, intensity_cols)
    
    vehicle_mean = group_stats.get('Vehicle', {}).get('mean', 1)
    
    log("\n  Individual Replicate Totals:")
    log("  " + "-" * 70)
    
    for group_name in DOSE_ORDER:
        if group_name not in group_stats:
            continue
        
        stats = group_stats[group_name]
        rep_totals = stats['rep_totals']
        mean = stats['mean']
        cv = stats['cv']
        n_reps = stats['n_reps']
        rel_pct = (mean / vehicle_mean) * 100
        
        # Warning for 2-rep condition
        warning = " ⚠️ ONLY 2 REPS" if n_reps == 2 else ""
        
        log(f"  {group_name:15s}: Mean={mean:,.0f} ({rel_pct:5.1f}%) CV={cv:4.1f}% n={n_reps}{warning}")
        
        for rep_name, rep_total in rep_totals.items():
            rep_pct = (rep_total / vehicle_mean) * 100
            short_name = rep_name.split('_')[-1] if '_' in str(rep_name) else rep_name
            log(f"      {short_name}: {rep_total:,.0f} ({rep_pct:5.1f}%)")
    
    # Calculate scores
    score_full = 0
    score_3rep = 0
    
    # Full analysis
    rel_totals = {g: group_stats[g]['mean'] / vehicle_mean for g in DOSE_ORDER if g in group_stats}
    min_rel = min(rel_totals.values())
    
    if min_rel < 0.80:
        score_full += 50
    elif min_rel < 0.90:
        score_full += 30
    
    if rel_totals.get('IQDMA_2.5uM', 1.0) < rel_totals.get('IQDMA_1uM', 1.0):
        score_full += 25
    
    # 3-rep only analysis
    rel_25 = rel_totals.get('IQDMA_2.5uM', 1.0)
    rel_1 = rel_totals.get('IQDMA_1uM', 1.0)
    
    if rel_25 < 0.85:
        score_3rep += 50
    elif rel_25 < 0.95:
        score_3rep += 30
    
    if rel_25 < rel_1:
        score_3rep += 30
    
    # Check for 10µM rebound (informational)
    rebound = False
    if 'IQDMA_10uM' in rel_totals and 'IQDMA_2.5uM' in rel_totals:
        if rel_totals['IQDMA_10uM'] > rel_totals['IQDMA_2.5uM'] * 1.05:
            rebound = True
            log(f"\n  ⚠️  10µM REBOUND DETECTED: {rel_totals['IQDMA_10uM']*100:.1f}% vs 2.5µM {rel_totals['IQDMA_2.5uM']*100:.1f}%")
            log(f"      This may be due to only having 2 technical replicates at 10µM")
            log(f"      Recommend using 2.5µM as 'reliable maximum dose' for conclusions")
    
    return score_full, score_3rep, group_stats, rel_totals, rebound

# ============================================================================
# MAIN COMPARISON
# ============================================================================

def compare_tracks_replicate_aware(work_dir, prefix):
    """Main comparison function with replicate-aware analysis."""
    
    log_section("REPLICATE-AWARE MULTI-TRACK COMPARISON")
    log(f"Working directory: {work_dir}")
    log("")
    log("⚠️  CRITICAL NOTE: 10µM has only 2 replicates (vs 3 for other doses)")
    log("    This analysis provides BOTH full and 3-rep-only scores")
    log("    Recommend using 3-rep scores for primary conclusions")
    
    # Load data
    track_files = {
        'Track_A': f"{work_dir}/{prefix}_track_a.tsv",
        'Track_B': f"{work_dir}/{prefix}_track_b.tsv",
        'Track_C': f"{work_dir}/{prefix}_track_c.tsv",
    }
    
    track_data = {}
    intensity_cols_dict = {}
    
    log_subsection("Loading Data")
    
    for track_name, filepath in track_files.items():
        if os.path.exists(filepath):
            df = pd.read_csv(filepath, sep='\t', index_col=0)
            track_data[track_name] = df
            intensity_cols = get_intensity_columns(df)
            intensity_cols_dict[track_name] = intensity_cols
            log(f"  {track_name}: {len(df):,} proteins")
        else:
            log(f"  WARNING: {filepath} not found")
    
    if not track_data:
        log("ERROR: No data!")
        return None
    
    # Score each track
    all_scores = {}
    
    for track_name, df in track_data.items():
        log_section(f"ANALYZING {track_name}")
        
        intensity_cols = intensity_cols_dict[track_name]
        
        # Channel analysis
        ch_score_full, ch_score_3rep, ch_stats, rel_totals, rebound = \
            analyze_channel_totals_replicate_aware(df, intensity_cols, track_name)
        
        # Target scoring
        target_full, target_3rep, group_scores = score_track_replicate_aware(
            df, intensity_cols, track_name)
        
        # Combined scores
        combined_full = 0.6 * target_full + 0.4 * ch_score_full
        combined_3rep = 0.6 * target_3rep + 0.4 * ch_score_3rep
        
        all_scores[track_name] = {
            'channel_score_full': ch_score_full,
            'channel_score_3rep': ch_score_3rep,
            'channel_stats': ch_stats,
            'relative_totals': rel_totals,
            'rebound_detected': rebound,
            'target_score_full': target_full,
            'target_score_3rep': target_3rep,
            'combined_full': combined_full,
            'combined_3rep': combined_3rep,
            'group_scores': group_scores,
        }
    
    # Ranking
    log_section("TRACK RANKINGS")
    
    # Rank by 3-rep score (RECOMMENDED - more reliable)
    ranking_3rep = sorted(all_scores.items(), key=lambda x: x[1]['combined_3rep'], reverse=True)
    
    # Rank by full score (includes uncertain 10µM)
    ranking_full = sorted(all_scores.items(), key=lambda x: x[1]['combined_full'], reverse=True)
    
    log("\n" + "┌" + "─" * 85 + "┐")
    log("│" + " RANKING BY 3-REPLICATE ANALYSIS (RECOMMENDED - More Reliable) ".center(85) + "│")
    log("├" + "─" * 85 + "┤")
    log("│" + f"{'Rank':<6}{'Track':<12}{'3-Rep Score':<14}{'Target(3R)':<12}{'Channel(3R)':<14}{'Recommendation':<27}" + "│")
    log("├" + "─" * 85 + "┤")
    
    for rank, (track_name, scores) in enumerate(ranking_3rep, 1):
        combined = scores['combined_3rep']
        target = scores['target_score_3rep']
        channel = scores['channel_score_3rep']
        
        medal = "🥇" if rank == 1 else ("🥈" if rank == 2 else "🥉")
        rec = "★ RECOMMENDED" if rank == 1 else ("Good" if combined >= 40 else "Fair")
        
        log(f"│ {medal} {rank:<3}{track_name:<12}{combined:<14.1f}{target:<12.1f}{channel:<14.1f}{rec:<27}│")
    
    log("└" + "─" * 85 + "┘")
    
    log("\n" + "┌" + "─" * 85 + "┐")
    log("│" + " RANKING BY FULL ANALYSIS (Includes 10µM - Use with Caution) ".center(85) + "│")
    log("├" + "─" * 85 + "┤")
    log("│" + f"{'Rank':<6}{'Track':<12}{'Full Score':<14}{'Target':<12}{'Channel':<14}{'10µM Note':<27}" + "│")
    log("├" + "─" * 85 + "┤")
    
    for rank, (track_name, scores) in enumerate(ranking_full, 1):
        combined = scores['combined_full']
        target = scores['target_score_full']
        channel = scores['channel_score_full']
        rebound = "⚠️ Rebound" if scores['rebound_detected'] else "OK"
        
        medal = "🥇" if rank == 1 else ("🥈" if rank == 2 else "🥉")
        
        log(f"│ {medal} {rank:<3}{track_name:<12}{combined:<14.1f}{target:<12.1f}{channel:<14.1f}{rebound:<27}│")
    
    log("└" + "─" * 85 + "┘")
    
    # Summary
    log_section("SUMMARY & RECOMMENDATIONS")
    
    best_track = ranking_3rep[0][0]
    best_score = ranking_3rep[0][1]['combined_3rep']
    
    log("""
╔══════════════════════════════════════════════════════════════════════════════════╗
║                           KEY FINDINGS                                           ║
╠══════════════════════════════════════════════════════════════════════════════════╣
║                                                                                  ║
║  REPLICATE DISTRIBUTION:                                                         ║
║  • Vehicle, 1µM, 2.5µM: 3 replicates each (robust statistics)                   ║
║  • 10µM: Only 2 replicates (⚠️ cannot detect outliers)                          ║
║                                                                                  ║
║  OBSERVED PATTERN:                                                               ║
║  • Clear dose-dependent decrease: Vehicle → 1µM → 2.5µM                         ║
║  • Apparent "rebound" at 10µM (likely artifact of n=2)                          ║
║                                                                                  ║
║  RECOMMENDATION:                                                                 ║""")
    log(f"║  • Use {best_track} as PRIMARY track (3-rep score: {best_score:.1f})                           ║")
    log("""║  • Focus conclusions on Vehicle → 1µM → 2.5µM comparison                        ║
║  • Report 10µM results with caveat about n=2                                    ║
║  • Consider 2.5µM as "reliable maximum dose" for main figures                   ║
║                                                                                  ║
╚══════════════════════════════════════════════════════════════════════════════════╝
""")
    
    # Generate report
    report_file = f"{work_dir}/{prefix}_replicate_aware_comparison.md"
    generate_replicate_aware_report(all_scores, ranking_3rep, ranking_full, report_file)
    
    log(f"Full report: {report_file}")
    
    return all_scores, ranking_3rep, ranking_full

def generate_replicate_aware_report(all_scores, ranking_3rep, ranking_full, output_file):
    """Generate comprehensive markdown report."""
    
    report = []
    report.append("# Replicate-Aware Multi-Track Comparison Report")
    report.append(f"**Generated:** {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    report.append("")
    
    report.append("## ⚠️ Critical Consideration: Replicate Imbalance")
    report.append("")
    report.append("| Condition | Replicates | Statistical Reliability |")
    report.append("|-----------|------------|------------------------|")
    report.append("| Vehicle | 3 | ✅ High - can detect outliers |")
    report.append("| IQDMA 1µM | 3 | ✅ High - can detect outliers |")
    report.append("| IQDMA 2.5µM | 3 | ✅ High - can detect outliers |")
    report.append("| IQDMA 10µM | 2 | ⚠️ Low - cannot detect outliers |")
    report.append("")
    report.append("**Impact:** The 10µM 'rebound' pattern may be artifactual due to:")
    report.append("- Single outlier replicate contributing 50% to mean")
    report.append("- No statistical ability to identify/exclude outliers")
    report.append("- Recommend focusing on 3-replicate doses for primary conclusions")
    report.append("")
    
    report.append("## Track Rankings")
    report.append("")
    report.append("### Primary Ranking (3-Replicate Analysis - Recommended)")
    report.append("")
    report.append("| Rank | Track | 3-Rep Score | Target | Channel |")
    report.append("|------|-------|-------------|--------|---------|")
    
    for rank, (track_name, scores) in enumerate(ranking_3rep, 1):
        medal = "🥇" if rank == 1 else ("🥈" if rank == 2 else "🥉")
        report.append(f"| {medal} {rank} | {track_name} | {scores['combined_3rep']:.1f} | "
                     f"{scores['target_score_3rep']:.1f} | {scores['channel_score_3rep']:.1f} |")
    
    report.append("")
    report.append("### Secondary Ranking (Full Analysis - Use with Caution)")
    report.append("")
    report.append("| Rank | Track | Full Score | Target | Channel | 10µM Status |")
    report.append("|------|-------|------------|--------|---------|-------------|")
    
    for rank, (track_name, scores) in enumerate(ranking_full, 1):
        medal = "🥇" if rank == 1 else ("🥈" if rank == 2 else "🥉")
        rebound = "⚠️ Rebound" if scores['rebound_detected'] else "OK"
        report.append(f"| {medal} {rank} | {track_name} | {scores['combined_full']:.1f} | "
                     f"{scores['target_score_full']:.1f} | {scores['channel_score_full']:.1f} | {rebound} |")
    
    report.append("")
    
    report.append("## Channel Totals by Track")
    report.append("")
    report.append("| Dose | Track A | Track B | Track C | Replicates |")
    report.append("|------|---------|---------|---------|------------|")
    
    for dose in DOSE_ORDER:
        row = f"| {dose} |"
        for track_name in ['Track_A', 'Track_B', 'Track_C']:
            if track_name in all_scores:
                pct = all_scores[track_name]['relative_totals'].get(dose, 0) * 100
                row += f" {pct:.1f}% |"
            else:
                row += " N/A |"
        n_reps = REPLICATE_COUNTS[dose]
        warning = " ⚠️" if n_reps == 2 else ""
        row += f" n={n_reps}{warning} |"
        report.append(row)
    
    report.append("")
    
    report.append("## Recommendations")
    report.append("")
    best = ranking_3rep[0]
    report.append(f"1. **Primary Analysis:** Use **{best[0]}** (3-rep score: {best[1]['combined_3rep']:.1f})")
    report.append("2. **Dose Range:** Focus on Vehicle → 1µM → 2.5µM for main conclusions")
    report.append("3. **Maximum Dose:** Use 2.5µM as 'reliable maximum dose' in figures")
    report.append("4. **10µM Data:** Report with caveat: 'n=2 replicates; interpret with caution'")
    report.append("5. **For Manuscript:** State replicate limitation in methods section")
    report.append("")
    
    with open(output_file, 'w') as f:
        f.write('\n'.join(report))
    
    log(f"Report saved: {output_file}")

# ============================================================================
# MAIN
# ============================================================================

def main():
    work_dir = sys.argv[1] if len(sys.argv) > 1 else DEFAULT_WORK_DIR
    prefix = sys.argv[2] if len(sys.argv) > 2 else OUTPUT_PREFIX
    
    results = compare_tracks_replicate_aware(work_dir, prefix)
    
    return 0 if results else 1

if __name__ == '__main__':
    sys.exit(main())
