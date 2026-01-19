#!/usr/bin/env python3
"""
Rename chains in a PDB file for use with diffusion models.

Chain naming convention:
- Alpha chain -> L
- Beta chain -> H  
- Target chain(s) -> T (residue numbers reset starting from 1)

Usage:
    python rename_chains.py input.pdb -a A -b B -t C,D,E -o output.pdb
"""

import argparse
import sys
from pathlib import Path
from Bio.PDB import PDBParser, PDBIO, Structure, Model, Chain
from Bio.PDB.Residue import Residue
import warnings
from Bio import BiopythonWarning

# Suppress PDB warnings
warnings.simplefilter('ignore', BiopythonWarning)


def rename_chains(structure, alpha_chain_id, beta_chain_id, target_chain_ids):
    """
    Rename chains in a structure.
    
    Args:
        structure: BioPython Structure object
        alpha_chain_id: Original chain ID for alpha chain (will become L)
        beta_chain_id: Original chain ID for beta chain (will become H)
        target_chain_ids: List of original chain IDs for target chains (will become T)
        
    Returns:
        New structure with renamed chains
    """
    new_structure = Structure.Structure('renamed')
    new_model = Model.Model(0)
    new_structure.add(new_model)
    
    # Track which chains we've processed
    processed_chains = set()
    
    # Process chains in order: H (beta), L (alpha), T (targets)
    # This ensures consistent ordering in output
    
    # Process beta chain -> H
    if beta_chain_id:
        for model in structure:
            for chain in model:
                if chain.id == beta_chain_id:
                    new_chain = Chain.Chain('H')
                    for residue in chain:
                        # Keep original residue ID
                        new_residue = Residue(residue.id, residue.resname, residue.segid)
                        for atom in residue:
                            new_residue.add(atom.copy())
                        new_chain.add(new_residue)
                    if len(new_chain) > 0:
                        new_model.add(new_chain)
                        processed_chains.add(beta_chain_id)
                        print(f"  Chain {beta_chain_id} -> H ({len(new_chain)} residues)")
            break
    
    # Process alpha chain -> L
    if alpha_chain_id:
        for model in structure:
            for chain in model:
                if chain.id == alpha_chain_id:
                    new_chain = Chain.Chain('L')
                    for residue in chain:
                        # Keep original residue ID
                        new_residue = Residue(residue.id, residue.resname, residue.segid)
                        for atom in residue:
                            new_residue.add(atom.copy())
                        new_chain.add(new_residue)
                    if len(new_chain) > 0:
                        new_model.add(new_chain)
                        processed_chains.add(alpha_chain_id)
                        print(f"  Chain {alpha_chain_id} -> L ({len(new_chain)} residues)")
            break
    
    # Process target chains -> T (with renumbered residues)
    if target_chain_ids:
        new_chain = Chain.Chain('T')
        residue_counter = 1
        
        for target_id in target_chain_ids:
            for model in structure:
                for chain in model:
                    if chain.id == target_id:
                        chain_start = residue_counter
                        for residue in chain:
                            # Skip heteroatoms (water, ligands, etc.)
                            if residue.id[0] != ' ':
                                continue
                            
                            # Create new residue with renumbered ID
                            new_res_id = (' ', residue_counter, ' ')
                            new_residue = Residue(new_res_id, residue.resname, residue.segid)
                            for atom in residue:
                                new_residue.add(atom.copy())
                            new_chain.add(new_residue)
                            residue_counter += 1
                        
                        processed_chains.add(target_id)
                        print(f"  Chain {target_id} -> T (residues {chain_start}-{residue_counter-1})")
                break
        
        if len(new_chain) > 0:
            new_model.add(new_chain)
    
    return new_structure, processed_chains


def main():
    parser = argparse.ArgumentParser(
        description='Rename chains in a PDB file for diffusion models',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='''
Example:
    python rename_chains.py input.pdb -a A -b B -t C,D,E -o output.pdb
    
This renames:
    - Chain A (alpha) -> L
    - Chain B (beta) -> H
    - Chains C, D, E (targets) -> T (combined, renumbered from 1)
''')
    
    parser.add_argument('input_pdb', type=Path, help='Input PDB file')
    parser.add_argument('-a', '--alpha', type=str, default=None,
                        help='Alpha chain ID (will be renamed to L)')
    parser.add_argument('-b', '--beta', type=str, default=None,
                        help='Beta chain ID (will be renamed to H)')
    parser.add_argument('-t', '--target', type=str, default=None,
                        help='Target chain ID(s), comma-separated (will be renamed to T)')
    parser.add_argument('-o', '--output', type=Path, default=None,
                        help='Output PDB file (default: input_renamed.pdb)')
    
    args = parser.parse_args()
    
    # Validate input
    if not args.input_pdb.exists():
        print(f"Error: Input file not found: {args.input_pdb}")
        sys.exit(1)
    
    if not args.alpha and not args.beta and not args.target:
        print("Error: At least one of --alpha, --beta, or --target must be specified")
        sys.exit(1)
    
    # Parse target chains
    target_chains = []
    if args.target:
        target_chains = [c.strip() for c in args.target.split(',')]
    
    print(f"Input: {args.input_pdb}")
    print(f"Chain mappings:")
    if args.alpha:
        print(f"  Alpha: {args.alpha} -> L")
    if args.beta:
        print(f"  Beta: {args.beta} -> H")
    if target_chains:
        print(f"  Target: {', '.join(target_chains)} -> T (renumbered)")
    
    # Parse structure
    print(f"\nParsing PDB file...")
    pdb_parser = PDBParser(QUIET=True)
    structure = pdb_parser.get_structure('input', args.input_pdb)
    
    # Get available chains
    available_chains = [c.id for model in structure for c in model]
    print(f"Available chains: {available_chains}")
    
    # Validate requested chains exist
    requested_chains = []
    if args.alpha:
        requested_chains.append(args.alpha)
    if args.beta:
        requested_chains.append(args.beta)
    requested_chains.extend(target_chains)
    
    missing = [c for c in requested_chains if c not in available_chains]
    if missing:
        print(f"Warning: Chains not found in PDB: {missing}")
    
    # Rename chains
    print(f"\nRenaming chains...")
    renamed_structure, processed = rename_chains(
        structure, args.alpha, args.beta, target_chains
    )
    
    # Determine output file
    if args.output:
        output_file = args.output
    else:
        output_file = args.input_pdb.parent / f"{args.input_pdb.stem}_renamed.pdb"
    
    # Write output
    print(f"\nWriting output to: {output_file}")
    io = PDBIO()
    io.set_structure(renamed_structure)
    io.save(str(output_file))
    
    print(f"✓ Successfully renamed {len(processed)} chains")


if __name__ == "__main__":
    main()
