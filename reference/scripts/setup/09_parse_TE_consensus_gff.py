# Parse the FlyBase TE consensus GFF: keep D. melanogaster TEs in the TE list, rename FBte IDs to TE names, then check lengths
# Organized from: 12_parse_TE_consensus_gff.ipynb + 13_validate_TE_consensus_gff.ipynb (notebooks, merged into one script Dec 30, 2026)
# STATUS: reviewed (Dec 30, 2026)
# Run from reference/scripts/setup/:  python3 09_parse_TE_consensus_gff.py
# Input:  ../../annotations/transposon_sequence_set.gff (FlyBase TE consensus annotation)
#         ../../annotations/dmel_TE_list_table.txt (setup 04; first column = TE name)
# Output: ../../annotations/TEcon_transposon_sequence_set_renamed.gff -> Fig 3F-G (TE consensus features)
#         printed check: TE list length vs GFF parent length per TE (was a separate setup step)
#         result when run (Dec 2026): 119 passed, 0 failed, 8 missing from the GFF
#         (G4, looper1, Tom1, rooA, G6, jockey2, G5, gypsy1: no consensus features for these in Fig 3F-G)

import sys

def load_valid_tes(te_list_path):
    """Loads the TE list table and returns a set of valid TE names (first column)."""
    valid_tes = set()
    with open(te_list_path, 'r') as f:
        for line in f:
            if not line.strip() or line.startswith('TE'): 
                continue
            parts = line.strip().split()
            if len(parts) >= 1:
                valid_tes.add(parts[0])
    return valid_tes

def filter_and_rename_gff(gff_input, gff_output, valid_tes):
    fb_to_te = {}

    # Pass 1: Find the FlyBase IDs that are Dmel AND in our table
    with open(gff_input, 'r') as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
                
            cols = line.strip().split('\t')
            if len(cols) != 9:
                continue
            
            fb_id = cols[0]
            attributes = cols[8]
            
            # Only look at parent rows to establish the mapping
            if "ID=" in attributes and fb_id.startswith('FBte') and fb_id not in fb_to_te:
                for attr in attributes.split(';'):
                    if attr.startswith('name='):
                        raw_name = attr.split('=')[1]
                        
                        # 1. Check if it's a Drosophila melanogaster annotation
                        if raw_name.startswith('Dmel\\'):
                            # Clean the name (e.g., "Dmel\Idefix" -> "Idefix")
                            base_name = raw_name.replace('Dmel\\', '').split('\\')[0]
                            
                            # 2. Check if it's in our valid TE table
                            if base_name in valid_tes:
                                fb_to_te[fb_id] = base_name
                        break

    print(f"Found {len(fb_to_te)} valid Dmel TEs that match the table. Filtering and rewriting...")

    # Pass 2: Rewrite the GFF, keeping ONLY the mapped TEs
    kept_rows = 0
    skipped_rows = 0
    
    with open(gff_input, 'r') as f_in, open(gff_output, 'w') as f_out:
        for line in f_in:
            if line.startswith('#'):
                f_out.write(line)
                continue
                
            cols = line.strip().split('\t')
            if len(cols) == 9:
                fb_id = cols[0]
                
                # If this FlyBase ID is in our approved dictionary, process and keep it
                if fb_id in fb_to_te:
                    te_name = fb_to_te[fb_id]
                    
                    # 1. Replace the SeqID (Column 1)
                    cols[0] = te_name
                    
                    # 2. Replace the ID attribute in Column 9 (e.g., ID=FBte0000104 -> ID=Idefix)
                    cols[8] = cols[8].replace(f"ID={fb_id}", f"ID={te_name}")
                    
                    # Rebuild and write the line
                    line = '\t'.join(cols) + '\n'
                    f_out.write(line)
                    kept_rows += 1
                else:
                    # Drop annotations that aren't Dmel or aren't in the table
                    skipped_rows += 1

    print(f"Done! Wrote {kept_rows} rows to new GFF. Skipped {skipped_rows} rows.")
    print(f"Saved to: {gff_output}")

def get_gff_parent_lengths(gff_path):
    """Scans the GFF and records the lengths of all parent TEs."""
    gff_lengths = {}
    with open(gff_path, 'r') as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
                
            cols = line.strip().split('\t')
            if len(cols) != 9:
                continue
            
            te_name = cols[0]
            attributes = cols[8]
            
            # Still use the ID rule to only look at parent annotations
            if "ID=" not in attributes:
                continue
                
            # Calculate GFF Length (End - Start + 1)
            gff_start = int(cols[3])
            gff_end = int(cols[4])
            gff_length = (gff_end - gff_start) + 1
            
            gff_lengths[te_name] = gff_length
            
    return gff_lengths

def validate_fasta_against_gff(te_list_path, gff_lengths):
    """Goes through the TE list table and checks each TE length against the GFF."""
    passed = 0
    failed = 0
    missing = 0
    
    print(f"{'TE Name (FASTA)':<17} | {'FASTA Len':<9} | {'GFF Len':<9} | {'Status'}")
    print("-" * 65)
    
    with open(te_list_path, 'r') as f:
        for line in f:
            if not line.strip() or line.startswith('TE'): 
                continue
                
            parts = line.strip().split()
            if len(parts) >= 4:
                te_name = parts[0]
                fasta_length = int(parts[3])
                
                # Check if this FASTA TE was found in our GFF dictionary
                if te_name in gff_lengths:
                    gff_length = gff_lengths[te_name]
                    
                    if gff_length == fasta_length:
                        status = "✅ PASS"
                        passed += 1
                    else:
                        diff = gff_length - fasta_length
                        status = f"❌ FAIL (diff: {diff:+d} bp)"
                        failed += 1
                        
                    print(f"{te_name:<17} | {fasta_length:<9} | {gff_length:<9} | {status}")
                else:
                    # It exists in the FASTA set, but there is no parent annotation in the GFF
                    print(f"{te_name:<17} | {fasta_length:<9} | {'N/A':<9} | ⚠️ MISSING IN GFF")
                    missing += 1

    # Print Summary
    print("-" * 65)
    print(f"SUMMARY: {passed} Passed, {failed} Failed, {missing} Missing from GFF")

if __name__ == "__main__":
    # Paths
    te_list_file = "../../annotations/dmel_TE_list_table.txt"
    renamed_gff_file = "../../annotations/TEcon_transposon_sequence_set_renamed.gff"
    
    # FlyBase TE consensus GFF
    original_gff_file = "../../annotations/transposon_sequence_set.gff"  
    
    # 1. Get the list of TEs we actually care about
    valid_te_set = load_valid_tes(te_list_file)
    
    # 2. Filter and rename the GFF
    filter_and_rename_gff(original_gff_file, renamed_gff_file, valid_te_set)

    # 3. Check: consensus length in the TE list vs parent feature length in the renamed GFF
    gff_lengths_dict = get_gff_parent_lengths(renamed_gff_file)
    validate_fasta_against_gff(te_list_file, gff_lengths_dict)
