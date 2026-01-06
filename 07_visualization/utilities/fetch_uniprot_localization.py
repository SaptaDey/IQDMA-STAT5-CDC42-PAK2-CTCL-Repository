#!/usr/bin/env python3
"""
================================================================================
UniProt Subcellular Localization Fetcher
================================================================================
Fetches subcellular location annotations for proteins from UniProt.
Creates a local cache for use in Fig 8.4 and other localization analyses.

VERSION: 1.0 | DATE: 2025-12-25
================================================================================
"""

import os
import sys
import time
import requests
import pandas as pd
from pathlib import Path

# Paths
BASE_DIR = Path('/mnt/storage_4t/pxdo35699_SPS_deep_2025')
CACHE_DIR = BASE_DIR / 'analyzed_dataset_30112025' / 'uniprot_cache'
CACHE_FILE = CACHE_DIR / 'subcellular_locations.tsv'

# UniProt API settings
UNIPROT_API = 'https://rest.uniprot.org/uniprotkb/search'
BATCH_SIZE = 100
RATE_LIMIT_DELAY = 0.5  # seconds between batches

# Subcellular location categories for mapping
LOCATION_CATEGORIES = {
    'Nucleus': ['nucleus', 'nucleoplasm', 'nucleolus', 'nuclear', 'chromatin', 'chromosome'],
    'Cytoplasm': ['cytoplasm', 'cytosol', 'cytoskeleton'],
    'Plasma membrane': ['plasma membrane', 'cell membrane', 'cell surface'],
    'Mitochondrion': ['mitochondri', 'mitochondrial matrix', 'mitochondrial membrane'],
    'Endoplasmic reticulum': ['endoplasmic reticulum', 'ER membrane', 'ER lumen'],
    'Golgi apparatus': ['golgi', 'trans-golgi'],
    'Lysosome': ['lysosome', 'lysosomal'],
    'Peroxisome': ['peroxisome', 'peroxisomal'],
    'Extracellular': ['secreted', 'extracellular', 'exosome'],
    'Ribosome': ['ribosome', 'ribosomal'],
}


def extract_uniprot_accession(protein_id):
    """Extract UniProt accession from protein ID string."""
    # Format: sp|Q8N0T1|RBIS_HUMAN or similar
    if pd.isna(protein_id):
        return None
    protein_id = str(protein_id)

    # Handle sp|ACCESSION|NAME format
    if '|' in protein_id:
        parts = protein_id.split('|')
        if len(parts) >= 2:
            return parts[1]

    # Handle direct accession
    if protein_id.startswith('sp_') or protein_id.startswith('tr_'):
        return protein_id.split('_')[1] if '_' in protein_id else None

    return protein_id if len(protein_id) == 6 else None


def categorize_location(location_string):
    """Map raw UniProt subcellular location to category."""
    if pd.isna(location_string) or not location_string:
        return 'Unknown'

    location_lower = str(location_string).lower()

    for category, keywords in LOCATION_CATEGORIES.items():
        for keyword in keywords:
            if keyword in location_lower:
                return category

    return 'Other'


def fetch_uniprot_locations(accessions, use_cache=True):
    """
    Fetch subcellular locations for a list of UniProt accessions.

    Parameters:
    -----------
    accessions : list
        List of UniProt accession IDs
    use_cache : bool
        Whether to use cached results

    Returns:
    --------
    pd.DataFrame : DataFrame with accession, location_raw, location_category
    """
    CACHE_DIR.mkdir(parents=True, exist_ok=True)

    # Load cache if exists
    cached_data = {}
    if use_cache and CACHE_FILE.exists():
        cache_df = pd.read_csv(CACHE_FILE, sep='\t')
        cached_data = dict(zip(cache_df['accession'], cache_df['location_raw']))
        print(f"  Loaded {len(cached_data)} cached entries")

    # Find accessions not in cache
    accessions = [a for a in accessions if a and pd.notna(a)]
    unique_accessions = list(set(accessions))
    to_fetch = [a for a in unique_accessions if a not in cached_data]

    print(f"  Total unique accessions: {len(unique_accessions)}")
    print(f"  Already cached: {len(unique_accessions) - len(to_fetch)}")
    print(f"  To fetch: {len(to_fetch)}")

    # Fetch missing from UniProt
    fetched = {}
    if to_fetch:
        print(f"  Fetching from UniProt API (batches of {BATCH_SIZE})...")

        for i in range(0, len(to_fetch), BATCH_SIZE):
            batch = to_fetch[i:i+BATCH_SIZE]
            query = ' OR '.join([f'accession:{acc}' for acc in batch])

            params = {
                'query': query,
                'fields': 'accession,cc_subcellular_location',
                'format': 'tsv',
                'size': BATCH_SIZE
            }

            try:
                response = requests.get(UNIPROT_API, params=params, timeout=30)
                if response.status_code == 200:
                    lines = response.text.strip().split('\n')
                    if len(lines) > 1:
                        for line in lines[1:]:
                            parts = line.split('\t')
                            if len(parts) >= 2:
                                acc = parts[0]
                                loc = parts[1] if len(parts) > 1 else ''
                                fetched[acc] = loc
                    print(f"    Batch {i//BATCH_SIZE + 1}: fetched {len(lines)-1} entries")
                else:
                    print(f"    Batch {i//BATCH_SIZE + 1}: HTTP {response.status_code}")
            except Exception as e:
                print(f"    Batch {i//BATCH_SIZE + 1}: Error - {e}")

            time.sleep(RATE_LIMIT_DELAY)

    # Merge cached and fetched
    all_locations = {**cached_data, **fetched}

    # Update cache
    if fetched:
        cache_entries = [{'accession': k, 'location_raw': v} for k, v in all_locations.items()]
        cache_df = pd.DataFrame(cache_entries)
        cache_df.to_csv(CACHE_FILE, sep='\t', index=False)
        print(f"  Updated cache: {len(cache_df)} total entries")

    # Create result DataFrame
    results = []
    for acc in accessions:
        loc_raw = all_locations.get(acc, '')
        loc_cat = categorize_location(loc_raw)
        results.append({
            'accession': acc,
            'location_raw': loc_raw,
            'location_category': loc_cat
        })

    return pd.DataFrame(results)


def get_localization_for_proteins(protein_df, protein_col='Protein'):
    """
    Get subcellular localization for proteins in a DataFrame.

    Parameters:
    -----------
    protein_df : pd.DataFrame
        DataFrame with protein identifiers
    protein_col : str
        Column name containing protein IDs

    Returns:
    --------
    pd.DataFrame : Original DataFrame with added localization columns
    """
    # Extract accessions
    protein_df = protein_df.copy()
    protein_df['_accession'] = protein_df[protein_col].apply(extract_uniprot_accession)

    # Fetch locations
    accessions = protein_df['_accession'].dropna().tolist()
    loc_df = fetch_uniprot_locations(accessions)

    # Merge back
    loc_lookup = dict(zip(loc_df['accession'], loc_df['location_category']))
    protein_df['Subcellular_Location'] = protein_df['_accession'].map(loc_lookup).fillna('Unknown')
    protein_df.drop('_accession', axis=1, inplace=True)

    return protein_df


if __name__ == '__main__':
    # Test with sample proteins
    print("Testing UniProt localization fetcher...")

    test_proteins = [
        'sp|P42224|STAT1_HUMAN',
        'sp|P40763|STAT3_HUMAN',
        'sp|P42229|STAT5A_HUMAN',
        'sp|Q13153|PAK1_HUMAN',
        'sp|P60953|CDC42_HUMAN'
    ]

    test_df = pd.DataFrame({'Protein': test_proteins})
    result = get_localization_for_proteins(test_df)
    print("\nResults:")
    print(result)
