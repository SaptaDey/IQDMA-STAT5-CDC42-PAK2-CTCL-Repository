#!/usr/bin/env python3
"""
Add PAK Kinase Variants to CTCL Driver Micro-Database
======================================================
PXD035699: IQDMA Treatment of SeAx CTCL Cells

PAK kinases (PAK1, PAK2, PAK4) are proteins of interest in this study.
While PAKs are primarily overexpressed/amplified in cancer rather than mutated,
this script adds known variants from COSMIC and literature for comprehensive coverage.

Generated: 2025-12-05
"""

import hashlib
from datetime import datetime

# PAK Wild-type sequences from UniProt
PAK_SEQUENCES = {
    "PAK1": {
        "uniprot": "Q13153",
        "name": "Serine/threonine-protein kinase PAK 1",
        "sequence": """MSNNGLDIQDKPPAPPMRNTSTMIGAGSKDAGTLNHGSKPLPPNPEEKKKKDRFYRSILP
GDKTNKKKEKERPEISLPSDFEHTIHVGFDAVTGEFTGMPEQWARLLQTSNITKSEQKKN
PQAVLDVLEFYNSKKTSNSQKYMSFTDKSAEDYNSSNALNVKAVSETPAVPPVSEDEDDD
DDDATPPPVIAPRPEHTKSVYTRSVIEPLPVTPTRDVATSPISPTENNTTPPDALTRNTE
KQKKKPKMSDEEILEKLRSIVSVGDPKKKYTRFEKIGQGASGTVYTAMDVATGQEVAIKQ
MNLQQQPKKELIINEILVMRENKNPNIVNYLDSYLVGDELWVVMEYLAGGSLTDVVTETC
MDEGQIAAVCRECLQALEFLHSNQVIHRDIKSDNILLGMDGSVKLTDFGFCAQITPEQSK
RSTMVGTPYWMAPEVVTRKAYGPKVDIWSLGIMAIEMIEGEPPYLNENPLRALYLIATNG
TPELQNPEKLSAIFRDFLNRCLEMDVEKRGSAKELLQHQFLKIAKPLSSLTPLIAAAKEA
TKNNH"""
    },
    "PAK2": {
        "uniprot": "Q13177",
        "name": "Serine/threonine-protein kinase PAK 2",
        "sequence": """MSDNGELEDKPPAPPVRMSSTIFSTGGKDPLSANHSLKPLPSVPEEKKPRHKIISIFSGT
EKGSKKKEKERPEISPPSDFEHTIHVGFDAVTGEFTGMPEQWARLLQTSNITKLEQKKNP
QAVLDVLKFYDSNTVKQKYLSFTPPEKDGFPSGTPALNAKGTEAPAVVTEEEDDDEETAP
PVIAPRPDHTKSIYTRSVIDPVPAPVGDSHVDGAAKSLDKQKKKTKMTDEEIMEKLRTIV
SIGDPKKKYTRYEKIGQGASGTVFTATDVALGQEVAIKQINLQKQPKKELIINEILVMKE
LKNPNIVNFLDSYLVGDELFVVMEYLAGGSLTDVVTETCMDEAQIAAVCRECLQALEFLH
ANQVIHRDIKSDNVLLGMEGSVKLTDFGFCAQITPEQSKRSTMVGTPYWMAPEVVTRKAY
GPKVDIWSLGIMAIEMVEGEPPYLNENPLRALYLIATNGTPELQNPEKLSPIFRDFLNRC
LEMDVEKRGSAKELLQHPFLKLAKPLSSLTPLIMAAKEAMKSNR"""
    },
    "PAK4": {
        "uniprot": "O96013",
        "name": "Serine/threonine-protein kinase PAK 4",
        "sequence": """MFGKRKKRVEISAPSNFEHRVHTGFDQHEQKFTGLPRQWQSLIEESARRPKPLVDPACIT
SIQPGAPKTIVRGSKGAKDGALTLLLDEFENMSVTRSNSLRRDSPPPPARARQENGMPEE
PATTARGGPGKAGSRGRFAGHSEAGGGSGDRRRAGPEKRPKSSREGSGGPQESSRDKRPL
SGPDVGTPQPAGLASGAKLAAGRPFNTYPRADTDHPSRGAQGEPHDVAPNGPSAGGLAIP
QSSSSSSRPPTRARGAPSPGVLGPHASEPQLAPPACTPAAPAVPGPPGPRSPQREPQRVS
HEQFRAALQLVVDPGDPRSYLDNFIKIGEGSTGIVCIATVRSSGKLVAVKKMDLRKQQRR
ELLFNEVVIMRDYQHENVVEMYNSYLVGDELWVVMEFLEGGALTDIVTHTRMNEEQIAAV
CLAVLQALSVLHAQGVIHRDIKSDSILLTHDGRVKLSDFGFCAQVSKEVPRRKSLVGTPY
WMAPELISRLPYGPEVDIWSLGIMVIEMVDGEPPYFNEPPLKAMKMIRDNLPPRLKNLHK
VSPSLKGFLDRLLVRDPAQRATAAELLKHPFLAKAGPPASIVPLMRQNRTR"""
    }
}

# PAK variants from COSMIC and literature
# Note: PAKs are primarily amplified/overexpressed in cancer, not commonly mutated
# These are the known mutations from databases and literature
PAK_VARIANTS = [
    # ===== PAK1 variants (kinase domain and regulatory regions) =====
    # Note: PAK1 is primarily overexpressed in CTCL, not mutated
    ("PAK1", "Y131C", 131, "Y", "C", "Kinase_domain", "COSMIC - reduces dimerization"),
    ("PAK1", "Y429H", 429, "Y", "H", "Kinase_domain", "COSMIC - reduces dimerization"),
    ("PAK1", "T423E", 423, "T", "E", "Kinase_domain", "Phosphomimetic - constitutively active"),
    ("PAK1", "K299R", 299, "K", "R", "Kinase_domain", "Kinase-dead mutant - negative control"),
    ("PAK1", "E329K", 329, "E", "K", "Kinase_domain", "COSMIC - colorectal cancer"),
    ("PAK1", "R403H", 403, "R", "H", "Kinase_domain", "COSMIC reported"),

    # ===== PAK2 variants =====
    # PAK2 is associated with favorable prognosis in AML
    ("PAK2", "K278R", 278, "K", "R", "Kinase_domain", "Kinase-dead - experimental control"),
    ("PAK2", "T402E", 402, "T", "E", "Kinase_domain", "Phosphomimetic - constitutively active"),
    ("PAK2", "Y130C", 130, "Y", "C", "Regulatory", "Homologous to PAK1 Y131C"),

    # ===== PAK4 variants =====
    # PAK4 E329K is specifically mentioned in literature
    ("PAK4", "E329K", 329, "E", "K", "Kinase_domain", "Colorectal cancer - COSMIC validated"),
    ("PAK4", "S445N", 445, "S", "N", "Kinase_domain", "COSMIC - autophosphorylation site"),
    ("PAK4", "K350M", 350, "K", "M", "Kinase_domain", "Kinase-dead mutant"),
    ("PAK4", "M395I", 395, "M", "I", "Kinase_domain", "COSMIC reported"),
    ("PAK4", "R359C", 359, "R", "C", "Kinase_domain", "COSMIC reported"),
]


def clean_sequence(seq):
    """Remove whitespace and newlines from sequence."""
    return ''.join(seq.split())


def apply_mutation(sequence, position, wt_aa, mut_aa):
    """Apply a point mutation to a protein sequence."""
    seq = clean_sequence(sequence)
    idx = position - 1

    if mut_aa == "*":
        if idx < len(seq) and seq[idx] == wt_aa:
            return seq[:idx]
        return None

    if idx < len(seq):
        if seq[idx] == wt_aa:
            return seq[:idx] + mut_aa + seq[idx+1:]
        else:
            print(f"  WARNING: Expected {wt_aa} at position {position}, found {seq[idx]}")
            return None
    else:
        print(f"  WARNING: Position {position} out of range (seq length: {len(seq)})")
        return None


def generate_fasta_header(gene, mutation, category, validation, uniprot):
    """Generate FASTA header for variant."""
    return f">VARIANT|{gene}_{mutation}|{category} {gene} {mutation} mutant [{validation}] UniProt:{uniprot}"


def reverse_sequence(seq):
    """Reverse sequence for decoy generation."""
    return seq[::-1]


def calculate_md5(content):
    """Calculate MD5 hash of content."""
    return hashlib.md5(content.encode()).hexdigest()


def main():
    print("=" * 70)
    print("Adding PAK Kinase Variants to CTCL Driver Micro-Database")
    print("PXD035699: IQDMA Treatment of SeAx CTCL Cells")
    print(f"Generated: {datetime.now().isoformat()}")
    print("=" * 70)

    # Read existing expanded database
    existing_db_file = "/mnt/storage_4t/pxdo35699_SPS_deep_2025/databases/ctcl_driver_microdatabase_expanded.fasta"
    with open(existing_db_file, 'r') as f:
        existing_content = f.read()

    existing_entry_count = existing_content.count('>VARIANT|')
    print(f"\nExisting database entries: {existing_entry_count}")

    # Process PAK variants
    successful_variants = []
    failed_variants = []
    new_entries = []

    for gene, mutation, position, wt_aa, mut_aa, category, validation in PAK_VARIANTS:
        if gene not in PAK_SEQUENCES:
            print(f"SKIP: {gene} - no sequence available")
            failed_variants.append((gene, mutation, "No sequence"))
            continue

        pak_data = PAK_SEQUENCES[gene]
        wt_seq = pak_data["sequence"]
        uniprot = pak_data["uniprot"]

        mut_seq = apply_mutation(wt_seq, position, wt_aa, mut_aa)

        if mut_seq:
            header = generate_fasta_header(gene, mutation, category, validation, uniprot)
            new_entries.append((header, mut_seq))
            successful_variants.append((gene, mutation, category))
            print(f"OK: {gene}_{mutation} ({category})")
        else:
            failed_variants.append((gene, mutation, "Mutation failed"))
            print(f"FAIL: {gene}_{mutation}")

    # Generate FASTA content for new entries
    new_target_fasta = ""
    for header, seq in new_entries:
        formatted_seq = '\n'.join([seq[i:i+60] for i in range(0, len(seq), 60)])
        new_target_fasta += f"{header}\n{formatted_seq}\n"

    # Generate decoy content for new entries
    new_decoy_fasta = ""
    for header, seq in new_entries:
        decoy_header = header.replace(">VARIANT|", ">rev_VARIANT|")
        decoy_seq = reverse_sequence(seq)
        formatted_seq = '\n'.join([decoy_seq[i:i+60] for i in range(0, len(decoy_seq), 60)])
        new_decoy_fasta += f"{decoy_header}\n{formatted_seq}\n"

    # Update target database
    updated_target = existing_content + new_target_fasta
    output_dir = "/mnt/storage_4t/pxdo35699_SPS_deep_2025/databases/"

    target_file = output_dir + "ctcl_driver_microdatabase_expanded.fasta"
    with open(target_file, 'w') as f:
        f.write(updated_target)

    # Read existing target-decoy and update
    existing_td_file = output_dir + "ctcl_driver_microdatabase_expanded_target_decoy.fasta"
    with open(existing_td_file, 'r') as f:
        existing_td_content = f.read()

    # The existing TD file has targets then decoys
    # We need to add new targets after existing targets, and new decoys after existing decoys
    # Split by looking for the first decoy
    decoy_start = existing_td_content.find(">rev_VARIANT|")
    if decoy_start > 0:
        existing_targets = existing_td_content[:decoy_start]
        existing_decoys = existing_td_content[decoy_start:]
    else:
        existing_targets = existing_td_content
        existing_decoys = ""

    updated_td = existing_targets + new_target_fasta + existing_decoys + new_decoy_fasta

    td_file = output_dir + "ctcl_driver_microdatabase_expanded_target_decoy.fasta"
    with open(td_file, 'w') as f:
        f.write(updated_td)

    # Summary
    print("\n" + "=" * 70)
    print("SUMMARY - PAK VARIANTS ADDED")
    print("=" * 70)
    print(f"PAK variants attempted: {len(PAK_VARIANTS)}")
    print(f"PAK variants successful: {len(successful_variants)}")
    print(f"PAK variants failed: {len(failed_variants)}")

    total_target_entries = existing_entry_count + len(successful_variants)
    print(f"\nPrevious target entries: {existing_entry_count}")
    print(f"New PAK entries: {len(successful_variants)}")
    print(f"Total target entries: {total_target_entries}")
    print(f"Total entries (T+D): {total_target_entries * 2}")

    print(f"\nFiles updated:")
    print(f"  {target_file}")
    print(f"  {td_file}")

    print(f"\nMD5 checksums:")
    print(f"  Target: {calculate_md5(updated_target)}")
    print(f"  Target-Decoy: {calculate_md5(updated_td)}")

    print("\nPAK variants added:")
    for gene, mutation, category in successful_variants:
        print(f"  {gene}_{mutation} ({category})")

    if failed_variants:
        print("\nFailed variants:")
        for gene, mutation, reason in failed_variants:
            print(f"  {gene}_{mutation}: {reason}")

    return len(successful_variants), len(failed_variants)


if __name__ == "__main__":
    main()
