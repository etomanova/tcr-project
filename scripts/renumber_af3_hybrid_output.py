#!/usr/bin/env python3
"""
Renumber AlphaFold3 hybrid CIF output to match original PDB numbering.

This script handles hybrid structures where chains come from different source PDB files.
It maps residues from the AF3 output to the original PDB files based on sequence alignment,
and updates the residue numbering accordingly. Outputs a renumbered PDB file.

Usage:
    python renumber_af3_hybrid_output.py af3_hybrid.cif framework.pdb alpha_donor.pdb \
        --new_fw_chain_ids "A,B,C,E" --orig_fw_chain_ids "H,I,J,B" \
        --new_alpha_chain_id "D" --orig_alpha_chain_id "A"
"""

import argparse
import sys
from pathlib import Path
from typing import Dict, List, Tuple, Optional
from Bio.PDB import MMCIFParser, PDBParser, PDBIO, Structure, Model, Chain
from Bio.PDB.Residue import Residue
import warnings
from Bio import BiopythonWarning

# Suppress PDB warnings
warnings.simplefilter('ignore', BiopythonWarning)


def get_chain_sequence(chain) -> List[Tuple[str, Tuple]]:
    """
    Extract sequence information from a chain.
    
    Returns:
        List of (resname, residue_id) tuples for standard residues only
    """
    residues = []
    for residue in chain:
        # Skip water and heteroatoms (only keep standard residues)
        if residue.id[0] != ' ':
            continue
        residues.append((residue.resname, residue.id))
    return residues


def align_sequences(orig_seq: List[Tuple[str, Tuple]], 
                    hybrid_seq: List[Tuple[str, Tuple]]) -> Optional[Dict[int, Tuple]]:
    """
    Align hybrid sequence to original sequence and create mapping.
    
    The hybrid may have extra N-terminal residues (e.g. MET from AF3)
    and may be truncated at either end compared to the original.
    
    Args:
        orig_seq: List of (resname, residue_id) from original PDB
        hybrid_seq: List of (resname, residue_id) from hybrid CIF
        
    Returns:
        Dictionary mapping hybrid seq_id to original residue_id tuple, or None if no alignment
    """
    orig_names = [res[0] for res in orig_seq]
    hybrid_names = [res[0] for res in hybrid_seq]
    
    best_mapping = None
    best_score = 0
    best_hybrid_offset = 0
    best_orig_offset = 0
    
    # Try different offsets in both sequences
    # Hybrid may have extra N-terminal residues
    max_hybrid_offset = min(20, len(hybrid_names))
    # Original may also have different starting points
    max_orig_offset = min(20, len(orig_names))
    
    for hybrid_offset in range(max_hybrid_offset):
        for orig_offset in range(max_orig_offset):
            matches = 0
            match_length = min(len(hybrid_names) - hybrid_offset, len(orig_names) - orig_offset)
            
            if match_length < 5:  # Need at least 5 residues to match
                continue
            
            for i in range(match_length):
                if hybrid_names[hybrid_offset + i] == orig_names[orig_offset + i]:
                    matches += 1
            
            if matches > best_score:
                best_score = matches
                best_hybrid_offset = hybrid_offset
                best_orig_offset = orig_offset
    
    # Calculate match percentage
    match_length = min(len(hybrid_names) - best_hybrid_offset, len(orig_names) - best_orig_offset)
    
    if match_length > 0 and best_score >= 0.8 * match_length:
        mapping = {}
        
        for i in range(match_length):
            hybrid_idx = best_hybrid_offset + i
            orig_idx = best_orig_offset + i
            
            if hybrid_idx < len(hybrid_seq) and orig_idx < len(orig_seq):
                # Only map if residue names match
                if hybrid_seq[hybrid_idx][0] == orig_seq[orig_idx][0]:
                    hybrid_res_id = hybrid_seq[hybrid_idx][1]
                    orig_res_id = orig_seq[orig_idx][1]
                    
                    hybrid_seq_num = hybrid_res_id[1]
                    mapping[hybrid_seq_num] = orig_res_id
        
        return mapping
    
    return None


def renumber_structure(hybrid_structure: Structure.Structure,
                       chain_mappings: Dict[str, Dict[int, Tuple]],
                       chain_id_mappings: Dict[str, str]) -> Structure.Structure:
    """
    Create a new structure with renumbered residues and optionally renamed chains.
    Only keeps residues that have a mapping to the original PDB.
    
    Args:
        hybrid_structure: Original hybrid CIF structure
        chain_mappings: Dict mapping hybrid chain ID to (hybrid_seq_id -> orig_res_id)
        chain_id_mappings: Dict mapping hybrid chain ID to original chain ID (for output)
        
    Returns:
        New structure with renumbered residues (only mapped residues)
    """
    new_structure = Structure.Structure('renumbered')
    new_model = Model.Model(0)
    new_structure.add(new_model)
    
    skipped_count = {}
    
    for model in hybrid_structure:
        for chain in model:
            hybrid_chain_id = chain.id
            
            if hybrid_chain_id not in chain_mappings:
                print(f"  Warning: Chain {hybrid_chain_id} has no mapping, skipping")
                continue
            
            # Use original chain ID for output
            orig_chain_id = chain_id_mappings.get(hybrid_chain_id, hybrid_chain_id)
            new_chain = Chain.Chain(orig_chain_id)
            added_residues = set()
            skipped = 0
            
            for residue in chain:
                old_res_id = residue.id
                
                if old_res_id[1] in chain_mappings[hybrid_chain_id]:
                    new_res_id = chain_mappings[hybrid_chain_id][old_res_id[1]]
                    
                    # Skip if we already added this residue ID
                    if new_res_id in added_residues:
                        skipped += 1
                        continue
                    
                    # Create new residue with updated ID
                    new_residue = Residue(new_res_id, residue.resname, residue.segid)
                    
                    # Copy all atoms
                    for atom in residue:
                        new_residue.add(atom.copy())
                    
                    new_chain.add(new_residue)
                    added_residues.add(new_res_id)
                else:
                    skipped += 1
            
            if len(new_chain) > 0:
                new_model.add(new_chain)
            
            if skipped > 0:
                skipped_count[hybrid_chain_id] = skipped
        
        break  # Only process first model
    
    if skipped_count:
        print("\nSkipped extra residues not in original PDB:")
        for chain_id, count in sorted(skipped_count.items()):
            print(f"  Chain {chain_id}: {count} residues skipped")
    
    return new_structure


def main():
    parser = argparse.ArgumentParser(
        description='Renumber AF3 hybrid output to match original PDB numbering',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='''
Example:
    python renumber_af3_hybrid_output.py fold_hybrid.cif framework.pdb alpha_donor.pdb \\
        --new_fw_chain_ids "A,B,C,E" --orig_fw_chain_ids "H,I,J,B" \\
        --new_alpha_chain_id "D" --orig_alpha_chain_id "A"
        
This means:
    - Hybrid chain A -> Framework chain H
    - Hybrid chain B -> Framework chain I
    - Hybrid chain C -> Framework chain J
    - Hybrid chain E -> Framework chain B
    - Hybrid chain D -> Alpha donor chain A
''')
    
    parser.add_argument('af3_hybrid', type=Path, help='AF3 hybrid mmCIF file')
    parser.add_argument('framework_pdb', type=Path, help='Framework structure PDB file')
    parser.add_argument('alpha_donor_pdb', type=Path, help='Alpha chain donor PDB file')
    parser.add_argument('--new_fw_chain_ids', type=str, required=True,
                        help='Comma-separated chain IDs in the hybrid for framework chains')
    parser.add_argument('--orig_fw_chain_ids', type=str, required=True,
                        help='Comma-separated chain IDs in framework PDB (same order as new_fw_chain_ids)')
    parser.add_argument('--new_alpha_chain_id', type=str, required=True,
                        help='Chain ID in the hybrid for the alpha chain')
    parser.add_argument('--orig_alpha_chain_id', type=str, required=True,
                        help='Chain ID in alpha donor PDB')
    parser.add_argument('-o', '--output', type=Path, default=None,
                        help='Output PDB file (default: input_renumbered.pdb)')
    
    args = parser.parse_args()
    
    # Validate input files
    if not args.af3_hybrid.exists():
        print(f"Error: AF3 hybrid file not found: {args.af3_hybrid}")
        sys.exit(1)
    if not args.framework_pdb.exists():
        print(f"Error: Framework PDB file not found: {args.framework_pdb}")
        sys.exit(1)
    if not args.alpha_donor_pdb.exists():
        print(f"Error: Alpha donor PDB file not found: {args.alpha_donor_pdb}")
        sys.exit(1)
    
    # Parse chain ID mappings
    new_fw_chains = [c.strip() for c in args.new_fw_chain_ids.split(',')]
    orig_fw_chains = [c.strip() for c in args.orig_fw_chain_ids.split(',')]
    
    if len(new_fw_chains) != len(orig_fw_chains):
        print("Error: new_fw_chain_ids and orig_fw_chain_ids must have the same number of elements")
        sys.exit(1)
    
    # Build mapping dictionaries
    # hybrid_chain_id -> (source_pdb, orig_chain_id)
    chain_source = {}
    for new_id, orig_id in zip(new_fw_chains, orig_fw_chains):
        chain_source[new_id] = ('framework', orig_id)
    chain_source[args.new_alpha_chain_id] = ('alpha', args.orig_alpha_chain_id)
    
    print("Chain mappings:")
    for hybrid_id, (source, orig_id) in chain_source.items():
        print(f"  Hybrid {hybrid_id} -> {source} chain {orig_id}")
    
    # Parse structures
    print("\nParsing hybrid CIF file...")
    cif_parser = MMCIFParser(QUIET=True)
    hybrid_structure = cif_parser.get_structure('hybrid', args.af3_hybrid)
    
    print("Parsing framework PDB file...")
    pdb_parser = PDBParser(QUIET=True)
    framework_structure = pdb_parser.get_structure('framework', args.framework_pdb)
    
    print("Parsing alpha donor PDB file...")
    alpha_structure = pdb_parser.get_structure('alpha', args.alpha_donor_pdb)
    
    # Get chains from each structure
    hybrid_chains = {c.id: c for model in hybrid_structure for c in model}
    framework_chains = {c.id: c for model in framework_structure for c in model}
    alpha_chains = {c.id: c for model in alpha_structure for c in model}
    
    print(f"\nHybrid chains: {sorted(hybrid_chains.keys())}")
    print(f"Framework chains: {sorted(framework_chains.keys())}")
    print(f"Alpha donor chains: {sorted(alpha_chains.keys())}")
    
    # Create mappings for each chain
    chain_mappings = {}  # hybrid_chain_id -> {hybrid_seq_num -> orig_res_id}
    chain_id_mappings = {}  # hybrid_chain_id -> orig_chain_id
    alignment_summary = []
    
    print("\nAligning sequences and creating mappings...")
    
    for hybrid_chain_id, (source, orig_chain_id) in chain_source.items():
        print(f"\nChain {hybrid_chain_id} -> {source} chain {orig_chain_id}:")
        
        if hybrid_chain_id not in hybrid_chains:
            print(f"  Error: Chain {hybrid_chain_id} not found in hybrid structure")
            alignment_summary.append(f"Chain {hybrid_chain_id}: NOT IN HYBRID")
            continue
        
        # Get the appropriate source chain
        if source == 'framework':
            if orig_chain_id not in framework_chains:
                print(f"  Error: Chain {orig_chain_id} not found in framework PDB")
                alignment_summary.append(f"Chain {hybrid_chain_id}: ORIGINAL NOT FOUND")
                continue
            orig_chain = framework_chains[orig_chain_id]
        else:  # alpha
            if orig_chain_id not in alpha_chains:
                print(f"  Error: Chain {orig_chain_id} not found in alpha donor PDB")
                alignment_summary.append(f"Chain {hybrid_chain_id}: ORIGINAL NOT FOUND")
                continue
            orig_chain = alpha_chains[orig_chain_id]
        
        hybrid_chain = hybrid_chains[hybrid_chain_id]
        
        # Get sequences
        hybrid_seq = get_chain_sequence(hybrid_chain)
        orig_seq = get_chain_sequence(orig_chain)
        
        print(f"  Hybrid length: {len(hybrid_seq)}")
        print(f"  Original length: {len(orig_seq)}")
        
        # Show first few residues
        hybrid_names = ' '.join([res[0] for res in hybrid_seq[:8]])
        orig_names = ' '.join([res[0] for res in orig_seq[:8]])
        print(f"  Hybrid first 8: {hybrid_names}")
        print(f"  Original first 8: {orig_names}")
        
        # Align sequences
        mapping = align_sequences(orig_seq, hybrid_seq)
        
        if mapping:
            chain_mappings[hybrid_chain_id] = mapping
            chain_id_mappings[hybrid_chain_id] = orig_chain_id
            print(f"  ✓ Successfully mapped {len(mapping)} residues")
            alignment_summary.append(f"Chain {hybrid_chain_id} -> {orig_chain_id}: {len(mapping)} residues mapped")
        else:
            print(f"  ✗ Could not align sequences (insufficient similarity)")
            alignment_summary.append(f"Chain {hybrid_chain_id}: ALIGNMENT FAILED")
    
    if not chain_mappings:
        print("\n✗ Error: No chains could be aligned!")
        sys.exit(1)
    
    # Renumber the structure
    print("\nRenumbering structure...")
    renumbered_structure = renumber_structure(hybrid_structure, chain_mappings, chain_id_mappings)
    
    # Determine output file
    if args.output:
        output_file = args.output
    else:
        output_file = args.af3_hybrid.parent / f"{args.af3_hybrid.stem}_renumbered.pdb"
    
    print(f"\nWriting renumbered PDB to: {output_file}")
    
    io = PDBIO()
    io.set_structure(renumbered_structure)
    io.save(str(output_file))
    
    print("✓ Successfully wrote renumbered structure")
    
    # Summary
    print("\n" + "=" * 60)
    print("SUMMARY")
    print("=" * 60)
    for line in alignment_summary:
        print(line)
    print(f"\n✓ Output saved to: {output_file}")


if __name__ == "__main__":
    main()
