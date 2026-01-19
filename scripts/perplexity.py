import numpy as np
import matplotlib.pyplot as plt
import os
import json
import csv
import argparse

parser = argparse.ArgumentParser(description='Calculate perplexity for a PMPNN output')
parser.add_argument('--probs', '-p', type=str, required=True, help='Path to the probabilities NPZ file (PMPNN output)')
parser.add_argument('--fw_metadata', '-f', type=str, required=True, help='Path to the framework metadata JSON file')
parser.add_argument('--dn_metadata', '-d', type=str, required=True, help='Path to the donor metadata JSON file')
parser.add_argument('--name', '-n', type=str, default='results', help='Name/identifier for this sample')
parser.add_argument('--output_dir', '-o', type=str, default='./', help='Path to the output directory')
parser.add_argument('--save_results', '-s', action='store_true', help='Save the results to a CSV file')
parser.add_argument('--csv_file', '-c', type=str, default='perplexity_results.csv', help='CSV filename to append results to')
args = parser.parse_args()

MPNN_ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"

def main(args: argparse.Namespace):
    if args.save_results:
        os.makedirs(args.output_dir, exist_ok=True)


    # Load the .npz file
    probs = np.load(args.probs)
    results_dict = {}
    keys = probs.files
    probs_dict  = {key: probs[key] for key in probs.files}
    redesigned_positions = {idx: {"probs" :probs_dict["probs"][0][idx], "log_probs" : probs_dict["log_probs"][0][idx]} for idx in np.where(probs_dict["mask"][0])[0]}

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

    perplexity_total, perplexity_argmax_total = perplexity(probs_dict["log_probs"][0][:(len(true_sequence)-starting_position+1),:], true_sequence[starting_position-1:], argmax_seq[starting_position-1:], start_pos=1)
    print(f"\nTotal perplexity: {perplexity_total}")
    results_dict['total_perplexity'] = perplexity_total
    results_dict['total_perplexity_argmax'] = perplexity_argmax_total

    cdr1_perplexity, cdr1_perplexity_argmax = perplexity(probs_dict["log_probs"][0][:(len(true_sequence)-starting_position+1),:], true_sequence[starting_position-1:], argmax_seq[starting_position-1:], cdr_ranges='1')
    cdr2_perplexity, cdr2_perplexity_argmax = perplexity(probs_dict["log_probs"][0][:(len(true_sequence)-starting_position+1),:], true_sequence[starting_position-1:], argmax_seq[starting_position-1:], cdr_ranges='2')
    cdr3_perplexity, cdr3_perplexity_argmax = perplexity(probs_dict["log_probs"][0][:(len(true_sequence)-starting_position+1),:], true_sequence[starting_position-1:], argmax_seq[starting_position-1:], cdr_ranges='3')
    
    print(f"\nCDR1: {cdr1_perplexity}")
    print(f"\nCDR2: {cdr2_perplexity}")
    print(f"\nCDR3: {cdr3_perplexity}")
    
    results_dict['cdr1_perplexity'] = cdr1_perplexity
    results_dict['cdr2_perplexity'] = cdr2_perplexity
    results_dict['cdr3_perplexity'] = cdr3_perplexity
    results_dict['cdr1_perplexity_argmax'] = cdr1_perplexity_argmax
    results_dict['cdr2_perplexity_argmax'] = cdr2_perplexity_argmax
    results_dict['cdr3_perplexity_argmax'] = cdr3_perplexity_argmax
    if args.save_results:
        # Prepare row for CSV (convert numpy types to native Python types)
        csv_row = {
            'name': args.name,
            'total_perplexity': results_dict['total_perplexity'],
            'cdr1_perplexity': results_dict['cdr1_perplexity'],
            'cdr2_perplexity': results_dict['cdr2_perplexity'],
            'cdr3_perplexity': results_dict['cdr3_perplexity'],
            'total_perplexity_argmax': results_dict['total_perplexity_argmax'],
            'cdr1_perplexity_argmax': results_dict['cdr1_perplexity_argmax'],
            'cdr2_perplexity_argmax': results_dict['cdr2_perplexity_argmax'],
            'cdr3_perplexity_argmax': results_dict['cdr3_perplexity_argmax'],
            'true_sequence': results_dict['true_sequence'],
            'argmax_seq': results_dict['argmax_seq'],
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

def perplexity(log_probs, true_sequence, argmax_seq, start_pos=1, end_pos=127, cdr_ranges="1,2,3", alphabet=MPNN_ALPHABET):
    cdr_ranges_all = [
        (27, 38),
        (56, 65),
        (105, 117)
    ]
    cdr_rgs = [cdr_ranges_all[int(idx)-1] for idx in cdr_ranges.split(",")]

    positions = list(range(start_pos, end_pos+1))

    # Mask for CDR and not 'X'
    mask = np.array([
        any((start) <= pos <= end for start, end in cdr_rgs) and char != 'X' and argmax_char != 'X'
        for pos, char, argmax_char in zip(positions, true_sequence[start_pos-1:], argmax_seq)
    ])
    print("".join([str(int(m)) for m in mask]))
    print(argmax_seq)
    print(true_sequence[start_pos-1:])
    true_idx = np.array([alphabet.index(aa) for aa in true_sequence[start_pos-1:]])
    log_probs_true = log_probs[np.arange(len(true_idx)), true_idx]
    log_probs_cdr = log_probs_true[mask]

    perplexity = np.exp(-np.mean(log_probs_cdr))

    argmax_idx = np.array([alphabet.index(aa) for aa in argmax_seq[start_pos-1:]])
    log_probs_argmax = log_probs[np.arange(len(argmax_idx)), argmax_idx][mask]
    perplexity_argmax = np.exp(-np.mean(log_probs_argmax))
    return perplexity, perplexity_argmax

if __name__ == "__main__":
    args = parser.parse_args()
    main(args)
