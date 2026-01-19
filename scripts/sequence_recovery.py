import numpy as np
import matplotlib.pyplot as plt
import os
import json
import csv
import argparse

parser = argparse.ArgumentParser(description='Calculate sequence recovery for a PMPNN output')
parser.add_argument('--probs', '-p', type=str, required=True, help='Path to the probabilities NPZ file (PMPNN output)')
parser.add_argument('--fw_metadata', '-f', type=str, required=True, help='Path to the framework metadata JSON file')
parser.add_argument('--dn_metadata', '-d', type=str, required=True, help='Path to the donor metadata JSON file')
parser.add_argument('--name', '-n', type=str, default='results', help='Name/identifier for this sample')
parser.add_argument('--output_dir', '-o', type=str, default='./', help='Path to the output directory')
parser.add_argument('--save_results', '-s', action='store_true', help='Save the results to a CSV file')
parser.add_argument('--csv_file', '-c', type=str, default='sequence_recovery_results.csv', help='CSV filename to append results to')
args = parser.parse_args()

MPNN_ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"

def main(args: argparse.Namespace):
    if args.save_results:
        os.makedirs(args.output_dir, exist_ok=True)


    # Load the .npz file
    probs = np.load(args.probs)
    results_dict = {}
    #keys = probs.files
    #probs_dict  = {key: probs[key] for key in probs.files}
    #redesigned_positions = {idx: {"probs" :probs_dict["probs"][0][idx], "log_probs" : probs_dict["log_probs"][0][idx]} for idx in np.where(probs_dict["mask"][0])[0]}

    fw_metadata_dict = json.load(open(args.fw_metadata))
    fw_tcr_pair = fw_metadata_dict['tcr_pairs'][0]

    for chain in fw_tcr_pair['chains']:
        if chain['chain_type'] == 'VA':
            va_chain = chain
            break
    if va_chain is None:
        print("Error: couldn't find a VA chain for the framework TCR.")
        exit(1)
    
    va_sequence = va_chain['numbered_sequence']
    true_sequence = ''
    for i in range(1, 127+1):  
        key = f'A{i}'
        true_sequence += va_sequence.get(key, 'X')

    results_dict['true_sequence'] = true_sequence
    # NOTE: ProteinMPNN doesn't pad the sequence at the beginning, it always 
    # starts with the first true residue (non X). Thus, we need to look at 
    # the donor chain and infer if we should add padding from there.

    donor_metadata_dict = json.load(open(args.dn_metadata))
    donor_tcr_pair = donor_metadata_dict['tcr_pairs'][0]

    for chain in donor_tcr_pair['chains']:
        if chain['chain_type'] == 'VA':
            donor_va_chain = chain
            break

    donor_va_sequence = donor_va_chain['numbered_sequence']
    sorted_donor_va_sequence = sorted([(int(k[1:]), v) for k, v in donor_va_sequence.items() if k != ''], key=lambda x: x[0])
    starting_position = sorted_donor_va_sequence[0][0]
    print(f"Starting position for donor sequence: {starting_position}")

    donor_true_sequence = ''
    for i in range(1, 127 + 1):
        key = f'A{i}'
        donor_true_sequence += donor_va_sequence.get(key, 'X')
    results_dict['donor_true_sequence'] = donor_true_sequence

    argmax_seq = ''
    for i in range(1, starting_position):
        argmax_seq += 'X'
    for res in probs["S"]:
        argmax_seq += "".join([MPNN_ALPHABET[r] for r in res[:127 - starting_position+1]])
    results_dict['argmax_seq'] = argmax_seq
    print("\nTrue sequence:")
    print("Argmax sequence:")
    print("Donor true sequence:")
    print(true_sequence)
    print(argmax_seq)
    print(donor_true_sequence)

    total_seq_recovery = get_total_sequence_recovery(argmax_seq, true_sequence)
    (recovery, matches, total) = total_seq_recovery
    print(f"\nSequence recovery: {recovery * 100:.1f}% ({matches}/{total})")

    results_dict['total_seq_recovery'] = recovery
    results_dict['total_seq_recovery_matches'] = matches
    results_dict['total_seq_recovery_total'] = total

    for cdr in ["1", "2", "3"]:
        rec, matches, total = get_cdr_sequence_recovery(argmax_seq, true_sequence, cdr)
        print(f"CDR{cdr}: {rec * 100:.1f}% ({matches}/{total})")
    
        results_dict[f'cdr{cdr}_recovery'] = rec
        results_dict[f'cdr{cdr}_recovery_matches'] = matches
        results_dict[f'cdr{cdr}_recovery_total'] = total
    
    # Non-conserved residues recovery
    print("\nNon-conserved residues recovery (donor at position is not the same as the true sequence):")
    argmax_seq_masked = "".join([argmax_seq[i] if donor_true_sequence[i] != true_sequence[i] else 'X' for i in range(len(argmax_seq))])
    results_dict['argmax_seq_masked'] = argmax_seq_masked

    total_seq_recovery = get_total_sequence_recovery(argmax_seq_masked, true_sequence)
    (recovery, matches, total) = total_seq_recovery
    print(f"\nSequence recovery: {recovery * 100:.1f}% ({matches}/{total})")

    results_dict['non_conserved_seq_recovery'] = recovery
    results_dict['non_conserved_seq_recovery_matches'] = matches
    results_dict['non_conserved_seq_recovery_total'] = total

    for cdr in ["1", "2", "3"]:
        rec, matches, total = get_cdr_sequence_recovery(argmax_seq_masked, true_sequence, cdr)
        print(f"CDR{cdr}: {rec * 100:.1f}% ({matches}/{total})")
        results_dict[f'cdr{cdr}_non_conserved_recovery'] = rec
        results_dict[f'cdr{cdr}_non_conserved_recovery_matches'] = matches
        results_dict[f'cdr{cdr}_non_conserved_recovery_total'] = total
    
    if args.save_results:
        # Prepare row for CSV (convert numpy types to native Python types)
        csv_row = {
            'name': args.name,
            'total_recovery': float(results_dict['total_seq_recovery']),
            'total_matches': int(results_dict['total_seq_recovery_matches']),
            'total_positions': int(results_dict['total_seq_recovery_total']),
            'cdr1_recovery': float(results_dict['cdr1_recovery']),
            'cdr1_matches': int(results_dict['cdr1_recovery_matches']),
            'cdr1_total': int(results_dict['cdr1_recovery_total']),
            'cdr2_recovery': float(results_dict['cdr2_recovery']),
            'cdr2_matches': int(results_dict['cdr2_recovery_matches']),
            'cdr2_total': int(results_dict['cdr2_recovery_total']),
            'cdr3_recovery': float(results_dict['cdr3_recovery']),
            'cdr3_matches': int(results_dict['cdr3_recovery_matches']),
            'cdr3_total': int(results_dict['cdr3_recovery_total']),
            'non_conserved_recovery': float(results_dict['non_conserved_seq_recovery']),
            'non_conserved_matches': int(results_dict['non_conserved_seq_recovery_matches']),
            'non_conserved_total': int(results_dict['non_conserved_seq_recovery_total']),
            'cdr1_non_conserved_recovery': float(results_dict['cdr1_non_conserved_recovery']),
            'cdr1_non_conserved_matches': int(results_dict['cdr1_non_conserved_recovery_matches']),
            'cdr1_non_conserved_total': int(results_dict['cdr1_non_conserved_recovery_total']),
            'cdr2_non_conserved_recovery': float(results_dict['cdr2_non_conserved_recovery']),
            'cdr2_non_conserved_matches': int(results_dict['cdr2_non_conserved_recovery_matches']),
            'cdr2_non_conserved_total': int(results_dict['cdr2_non_conserved_recovery_total']),
            'cdr3_non_conserved_recovery': float(results_dict['cdr3_non_conserved_recovery']),
            'cdr3_non_conserved_matches': int(results_dict['cdr3_non_conserved_recovery_matches']),
            'cdr3_non_conserved_total': int(results_dict['cdr3_non_conserved_recovery_total']),
            'true_sequence': results_dict['true_sequence'],
            'argmax_seq': results_dict['argmax_seq'],
            'argmax_seq_cleaned': results_dict['argmax_seq'].replace('X', ''),
            'donor_true_sequence': results_dict['donor_true_sequence'],
        }
        
        csv_path = os.path.join(args.output_dir, args.csv_file)
        file_exists = os.path.exists(csv_path)
        
        with open(csv_path, 'a', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=csv_row.keys())
            if not file_exists:
                writer.writeheader()
            writer.writerow(csv_row)
        
        print(f"Results appended to {csv_path}")

def sequence_recovery(argmax_seq, true_sequence, cdr_ranges="1,2,3", start_pos=1, end_pos=128):
    cdr_ranges_all = [
        (27, 38),
        (56, 65),
        (105, 117)
    ]
    cdr_rgs = [cdr_ranges_all[int(idx)-1] for idx in cdr_ranges.split(",")]
    positions = list(range(start_pos, end_pos+1))
    mask = np.array([
        any(start <= pos <= end for start, end in cdr_rgs) and char != 'X'
        for pos, char in zip(positions, true_sequence)
    ])
    
    # Filter to only CDR non-X positions
    true_filtered = np.array(list(true_sequence))[mask]
    pred_filtered = np.array(list(argmax_seq))[mask]
    
    # Calculate recovery: fraction of matches
    matches = (true_filtered == pred_filtered).sum()
    total = len(true_filtered)
    
    recovery = matches / total if total > 0 else 0.0
    return recovery, matches, total

def get_total_sequence_recovery(argmax_seq, true_sequence):
    recovery, matches, total = sequence_recovery(argmax_seq, true_sequence, cdr_ranges="1,2,3")
    return recovery, matches, total

def get_cdr_sequence_recovery(argmax_seq, true_sequence, cdr_range):
    recovery, matches, total = sequence_recovery(argmax_seq, true_sequence, cdr_ranges=cdr_range)
    return recovery, matches, total





# #pmpnn_probs = os.path.join(FOLDED_PDB_DIR, "probs", os.path.basename(renumbering_output_path).replace(".pdb", ".npz"))

# # Load the probabilities
# probs = np.load(pmpnn_probs)
# keys = probs.files
# arr  = {key: probs[key] for key in keys}
# probs.keys()
# redesigned_positions = {idx: {"probs" :arr["probs"][0][idx], "log_probs" : arr["log_probs"][0][idx]} for idx in np.where(arr["mask"][0])[0]}
# redesigned_positions
# for res in probs["S"]:
#     for r in res:
#         print(f"{r} {MPNN_ALPHABET[r]}")

# #metadata_file = os.path.join(METADATA_PATH, f"{DONOR_PDB_ID}.json")
# metadata_file = os.path.join(METADATA_PATH, f"{FRAMEWORK_PDB_ID}.json")
# metadata_file

# metadata_dict = json.load(open(metadata_file))
# tcr_pair = metadata_dict['tcr_pairs'][0]

# for chain in tcr_pair['chains']:
#     if chain['chain_type'] == 'VA':
#         va_chain = chain
#         break

# va_sequence = va_chain['numbered_sequence']
# # va_sequence
# # donor_metadata_file = os.path.join(METADATA_PATH, f"{DONOR_PDB_ID}.json")
# # donor_metadata_dict = json.load(open(donor_metadata_file))
# # donor_tcr_pair = donor_metadata_dict['tcr_pairs'][0]

# # for chain in donor_tcr_pair['chains']:
# #     if chain['chain_type'] == 'VA':
# #         donor_va_chain = chain
# #         break

# # donor_va_sequence = donor_va_chain['numbered_sequence']
# # donor_va_sequence
# # donor_true_sequence = ''
# # for i in range(1, 128):  # 2 to 127 inclusive
# #     key = f'A{i}'
# #     donor_true_sequence += donor_va_sequence.get(key, 'X')
# # donor_true_sequence
# va_residues_sorted = sorted([(int(k[1:]), v) for k, v in va_sequence.items() if k != ''], key=lambda x: x[0])

# true_sequence = ''
# for i in range(1, 128):  # 2 to 127 inclusive
#     key = f'A{i}'
#     true_sequence += va_sequence.get(key, 'X')
# print("True sequence:")
# print("Argmax sequence:")
# print("Donor true sequence:")
# print(true_sequence)
# argmax_seq = ''
# for res in probs["S"]:
#     argmax_seq += "".join([MPNN_ALPHABET[r] for r in res[:127]])
# print(argmax_seq)
# print(donor_true_sequence)
# #print("".join([MPNN_ALPHABET[r] for r in res[:127]]))
if __name__ == "__main__":
    args = parser.parse_args()
    main(args)
print("." * (27-1) + "#" * (38+1-27) + "." * (56-38-1) + "#" * (65+1-56) + "." * (105-65-1) + "#" * (117+1-105) + "." * (127 + 1-117-1))