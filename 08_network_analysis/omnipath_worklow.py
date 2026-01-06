# Core Python packages
import omnipath as op
import decoupler as dc
import pandas as pd

#=============================================================================
# STEP 1: Get Intercellular Annotations (omnipath)
# This is where you categorize proteins
#=============================================================================

# Get all intercell annotations
intercell = op.requests.Intercell.get()

# Filter for cytokine-related categories
# OmniPath has "specific" scope categories like "interleukin"
cytokine_annotations = intercell[
    intercell['category'].str.contains('cytokine|interleukin|chemokine', case=False, na=False)
]

# Get ligands (secreted signaling molecules)
ligands = op.requests.Intercell.get(
    parent='ligand',
    topology='sec'  # secreted
)

# Get receptors
receptors = op.requests.Intercell.get(
    parent='receptor', 
    topology='pmtm'  # plasma membrane transmembrane
)

#=============================================================================
# STEP 2: Get Annotations Database (omnipath)
# For functional classification from multiple resources
#=============================================================================

# Query annotations for your protein list
your_proteins = ['IL6', 'TNF', 'IL1B', 'IL10', 'TGFB1', 'IL17A', 'IFNG']

annotations = op.requests.Annotations.get(
    proteins=your_proteins,
    resources=['GO_Intercell', 'UniProt_keyword', 'HPA_tissue']
)

# Get GO annotations specifically
go_annotations = op.requests.Annotations.get(
    resources='GO_Intercell'
)

#=============================================================================
# STEP 3: Build Custom Pro/Anti-Inflammatory Classification
# OmniPath doesn't have explicit pro/anti labels, so we build from GO terms
#=============================================================================

# Define pro-inflammatory GO terms
pro_inflammatory_go = [
    'GO:0050729',  # positive regulation of inflammatory response
    'GO:0006954',  # inflammatory response
    'GO:0006955',  # immune response
]

# Define anti-inflammatory GO terms  
anti_inflammatory_go = [
    'GO:0050728',  # negative regulation of inflammatory response
    'GO:0050777',  # negative regulation of immune response
]

# Alternatively, use curated lists based on intercell categories
# This queries the "specific" scope categories
interleukins = op.requests.Intercell.get(
    scope='specific',
    categories='interleukin'
)

chemokines = op.requests.Intercell.get(
    scope='specific', 
    categories='chemokine'
)

#=============================================================================
# STEP 4: Get Signaling Network for Pathway Context (omnipath)
#=============================================================================

# Get directed, signed PPI network
ppi = op.interactions.OmniPath().get(genesymbols=True)

# Filter for your pathways of interest
# Can filter by source database, curation effort, etc.
mapk_related = ppi[
    ppi['source_genesymbol'].str.contains('MAPK|ERK|MEK', na=False) |
    ppi['target_genesymbol'].str.contains('MAPK|ERK|MEK', na=False)
]

#=============================================================================
# STEP 5: Activity Inference (decoupler)
# Now use decoupler for enrichment analysis
#=============================================================================

# Get PROGENy pathway signatures
progeny = dc.get_progeny(organism='human', top=500)

# Get CollecTRI TF regulons  
collectri = dc.get_collectri(organism='human')

# Get kinase-substrate network for phosphoproteomics
# (decoupler doesn't have built-in kinase resource, use omnipath)
enzsub = op.interactions.EnzSub().get(genesymbols=True)
kinase_substrate = enzsub[enzsub['modification'] == 'phosphorylation']

# Run activity inference on your proteomics data
# Assuming `mat` is your expression matrix (genes x samples)
pathway_acts, pathway_pvals = dc.run_mlm(
    mat=your_expression_matrix,
    net=progeny,
    source='source',
    target='target', 
    weight='weight'
)

# Run consensus of multiple methods
results = dc.run_consensus(
    mat=your_expression_matrix,
    net=progeny
)