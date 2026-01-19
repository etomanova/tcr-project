#!/usr/bin/env python3

import argparse
import os
import json
import re
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

def find_consecutive_g_positions(sequence, min_consecutive=4):
    """
    Find positions in a sequence that are part of more than min_consecutive-1 subsequent Gs.
    
    Args:
        sequence (str): The protein sequence
        min_consecutive (int): Minimum number of consecutive Gs to consider (default: 4)
    
    Returns:
        list: List of 1-indexed positions that are part of consecutive G stretches
    """
    positions = []
    pattern = f'G{{{min_consecutive},}}'  # Match 4 or more consecutive Gs
    
    for match in re.finditer(pattern, sequence):
        start_pos = match.start() + 1  # Convert to 1-indexed
        end_pos = match.end()  # Convert to 1-indexed
        positions.extend(range(start_pos, end_pos + 1))
    
    return positions

def parse_pymol_selection(selection_string):
    """Parse PyMOL-style residue selection string into list of residue numbers."""
    residues = []
    
    # Split by '+' to get individual ranges or single residues
    parts = selection_string.split('+')
    
    for part in parts:
        if '-' in part:
            # It's a range
            start, end = part.split('-')
            residues.extend(range(int(start), int(end) + 1))
        else:
            # It's a single residue
            residues.append(int(part))
    
    return residues


def count_complete_backbone(pdb_file, chain_id):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure('protein', pdb_file)
    
    count = 0
    for residue in structure[0][chain_id]:
        if residue.id[0] == ' ':  # Standard residue
            if all(atom in residue for atom in ['N', 'CA', 'C', 'O']):
                count += 1
    
    return count, len(structure[0][chain_id])

# Output: [27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 56, 57, 58, 59, 60, 61, 62, 63, 64, 65]
parser = argparse.ArgumentParser()
parser.add_argument("--pdb_path", '-i', required=True, type=str, help="Path to the PDB file")
parser.add_argument("--chains", '-c', required=True, type=str, help="Chains to extract, separated by space")
parser.add_argument("--residues", '-r', type=str, default="27-38+56-65+105-117", help="Specific residues design, rest will be fixed, separated by + sign")
parser.add_argument("--output", '-o', type=str, default="fixed_positions.jsonl", help="Output JSON file path (optional)")

args = parser.parse_args()

pdbparser = PDBParser()

pdb_id = os.path.basename(args.pdb_path).split('.')[0]
structure = pdbparser.get_structure(pdb_id, args.pdb_path)
chains = {chain.id:seq1(''.join(residue.resname for residue in chain)) for chain in structure.get_chains()}

query_chains = args.chains.split()

# Create the output dictionary
result = {pdb_id: {}}
for chain_id in query_chains:
    if chain_id in chains:
        sequence = chains[chain_id]
        num_residues, _ = count_complete_backbone(args.pdb_path, chain_id)
        if args.residues:
            designed_positions = parse_pymol_selection(args.residues)
        else:
            designed_positions = find_consecutive_g_positions(sequence)
        
        all_positions = list(range(1, num_residues + 1))
        fixed_positions = [pos for pos in all_positions if pos not in designed_positions]
        result[pdb_id][chain_id] = fixed_positions
    else:
        result[pdb_id][chain_id] = []

# Output the result
#print(result)
if args.output:
    with open(args.output, 'w') as f:   
        json.dump(result, f, separators=(',', ':'))  # Compact format, no spaces
    print(f"Results saved to {args.output}")
else:
    print(json.dumps(result, separators=(',', ':')))