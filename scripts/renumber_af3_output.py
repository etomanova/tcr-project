#!/usr/bin/env python3
"""
Renumber AlphaFold3 CIF output to match original PDB numbering.
This script maps residues from AF3 output to the original PDB file
based on sequence alignment, and updates the residue numbering accordingly.
Outputs a renumbered PDB file.
"""

import sys
from pathlib import Path
from typing import Dict, List, Tuple, Optional
from collections import OrderedDict
from Bio.PDB import MMCIFParser, PDBParser, PDBIO, Structure, Model, Chain
from Bio.PDB.Residue import Residue
import warnings
from Bio import BiopythonWarning

# Suppress PDB warnings
warnings.simplefilter('ignore', BiopythonWarning)


def get_chain_sequences(structure: Structure.Structure) -> Dict[str, List[Tuple[str, Tuple]]]:
    """
    Extract sequence information from a structure.
    
    Returns:
        Dictionary mapping chain ID to list of (resname, residue_id) tuples
    """
    chains = {}
    
    for model in structure:
        for chain in model:
            chain_id = chain.id
            residues = []
            
            for residue in chain:
                # Skip water and heteroatoms (except for the main chain)
                if residue.id[0] != ' ':  # hetero flag
                    continue
                    
                resname = residue.resname
                res_id = residue.id  # (hetero_flag, seq_id, insertion_code)
                residues.append((resname, res_id))
            
            if residues:
                chains[chain_id] = residues
        break  # Only process first model
    
    return chains


def align_sequences(pdb_seq: List[Tuple[str, Tuple]], 
                    cif_seq: List[Tuple[str, Tuple]]) -> Optional[Dict[int, Tuple]]:
    """
    Align CIF sequence to PDB sequence and create mapping.
    
    Args:
        pdb_seq: List of (resname, residue_id) from PDB
        cif_seq: List of (resname, residue_id) from CIF
        
    Returns:
        Dictionary mapping CIF seq_id to PDB residue_id tuple, or None if no good alignment
    """
    # Extract just the residue names for comparison
    pdb_names = [res[0] for res in pdb_seq]
    cif_names = [res[0] for res in cif_seq]
    
    # Try to find the best alignment (handle cases where CIF has extra N-terminal residues)
    best_match = None
    best_score = 0
    best_offset = 0
    
    # Try different starting positions in CIF sequence
    max_offset = min(10, len(cif_names))
    
    for cif_offset in range(max_offset):
        # Calculate how many residues match starting from this offset in CIF
        matches = 0
        match_length = min(len(cif_names) - cif_offset, len(pdb_names))
        
        for i in range(match_length):
            if cif_offset + i < len(cif_names) and i < len(pdb_names):
                if cif_names[cif_offset + i] == pdb_names[i]:
                    matches += 1
        
        if matches > best_score:
            best_score = matches
            best_match = matches
            best_offset = cif_offset
    
    # Require at least 80% match
    match_length = min(len(cif_names) - best_offset, len(pdb_names))
    if best_match is not None and match_length > 0 and best_score >= 0.8 * match_length:
        mapping = {}
        
        # Map aligned residues
        for i in range(min(len(cif_names) - best_offset, len(pdb_names))):
            cif_idx = best_offset + i
            pdb_idx = i
            
            if cif_idx < len(cif_seq) and pdb_idx < len(pdb_seq):
                # Get the sequence IDs
                cif_res_id = cif_seq[cif_idx][1]
                pdb_res_id = pdb_seq[pdb_idx][1]
                
                # Map CIF seq_id to PDB res_id
                cif_seq_id = cif_res_id[1]  # Extract the numeric seq_id
                mapping[cif_seq_id] = pdb_res_id
        
        return mapping
    
    return None


def renumber_structure(cif_structure: Structure.Structure, 
                      chain_mappings: Dict[str, Dict[int, Tuple]]) -> Structure.Structure:
    """
    Create a new structure with renumbered residues.
    Only keeps residues that have a mapping to the original PDB.
    
    Args:
        cif_structure: Original CIF structure
        chain_mappings: Dict mapping chain ID to (cif_seq_id -> pdb_res_id)
        
    Returns:
        New structure with renumbered residues (only mapped residues)
    """
    new_structure = Structure.Structure('renumbered')
    new_model = Model.Model(0)
    new_structure.add(new_model)
    
    skipped_count = {}
    
    for model in cif_structure:
        for chain in model:
            chain_id = chain.id
            new_chain = Chain.Chain(chain_id)
            added_residues = set()  # Track which residue IDs we've already added
            skipped = 0
            
            for residue in chain:
                old_res_id = residue.id
                
                # Only keep residues that have a mapping to the original PDB
                if chain_id in chain_mappings and old_res_id[1] in chain_mappings[chain_id]:
                    new_res_id = chain_mappings[chain_id][old_res_id[1]]
                    
                    # Skip if we already added this residue ID (avoid duplicates)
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
                    # Skip residues not in the original PDB
                    skipped += 1
            
            if new_chain:
                new_model.add(new_chain)
            
            if skipped > 0:
                skipped_count[chain_id] = skipped
                
        break  # Only process first model
    
    if skipped_count:
        print("\nSkipped extra residues not in original PDB:")
        for chain_id, count in sorted(skipped_count.items()):
            print(f"  Chain {chain_id}: {count} residues skipped")
    
    return new_structure


def main():
    if len(sys.argv) != 3:
        print("Usage: python renumber_af3_output.py <af3_cif_file> <original_pdb_file>")
        print("\nExample:")
        print("  python renumber_af3_output.py fold_8eo8_model_0.cif 8eo8.pdb")
        sys.exit(1)
    
    af3_file = Path(sys.argv[1])
    pdb_file = Path(sys.argv[2])
    
    if not af3_file.exists():
        print(f"Error: AF3 file not found: {af3_file}")
        sys.exit(1)
    
    if not pdb_file.exists():
        print(f"Error: PDB file not found: {pdb_file}")
        sys.exit(1)
    
    print("Parsing PDB file...")
    pdb_parser = PDBParser(QUIET=True)
    pdb_structure = pdb_parser.get_structure('pdb', pdb_file)
    pdb_chains = get_chain_sequences(pdb_structure)
    print(f"Found {len(pdb_chains)} chains in PDB: {sorted(pdb_chains.keys())}")
    
    print("\nParsing CIF file...")
    cif_parser = MMCIFParser(QUIET=True)
    cif_structure = cif_parser.get_structure('cif', af3_file)
    cif_chains = get_chain_sequences(cif_structure)
    print(f"Found {len(cif_chains)} chains in CIF: {sorted(cif_chains.keys())}")
    
    print("\nAligning sequences and creating mappings...")
    chain_mappings = {}
    alignment_summary = []
    
    for cif_chain, cif_seq in sorted(cif_chains.items()):
        print(f"\nChain {cif_chain}:")
        print(f"  CIF length: {len(cif_seq)}")
        
        if cif_chain in pdb_chains:
            pdb_seq = pdb_chains[cif_chain]
            print(f"  PDB length: {len(pdb_seq)}")
            
            # Show first few residues
            cif_seq_str = ' '.join([f"{res[0]}" for res in cif_seq[:10]])
            pdb_seq_str = ' '.join([f"{res[0]}" for res in pdb_seq[:10]])
            print(f"  CIF first 10: {cif_seq_str}")
            print(f"  PDB first 10: {pdb_seq_str}")
            
            # Check if sequences match
            cif_names = [res[0] for res in cif_seq]
            pdb_names = [res[0] for res in pdb_seq]
            
            if cif_names == pdb_names:
                print(f"  ✓ Sequences match perfectly!")
            else:
                # Find differences
                matches = sum(1 for i in range(min(len(cif_names), len(pdb_names))) 
                            if cif_names[i] == pdb_names[i])
                match_pct = 100 * matches / min(len(cif_names), len(pdb_names))
                print(f"  ⚠ Sequences differ: {match_pct:.1f}% match")
            
            mapping = align_sequences(pdb_seq, cif_seq)
            
            if mapping:
                chain_mappings[cif_chain] = mapping
                print(f"  ✓ Successfully mapped {len(mapping)} residues")
                alignment_summary.append(f"Chain {cif_chain}: {len(mapping)} residues mapped")
            else:
                print(f"  ✗ Could not align sequences (insufficient similarity)")
                alignment_summary.append(f"Chain {cif_chain}: Alignment failed")
        else:
            print(f"  ⚠ Chain not found in PDB file")
            alignment_summary.append(f"Chain {cif_chain}: Not in PDB")
    
    if not chain_mappings:
        print("\n✗ Error: No chains could be aligned!")
        sys.exit(1)
    
    print("\nRenumbering structure...")
    renumbered_structure = renumber_structure(cif_structure, chain_mappings)
    
    # Generate output
    output_file = af3_file.parent / f"{af3_file.stem}_renumbered.pdb"
    
    print(f"\nWriting renumbered PDB to: {output_file}")
    
    io = PDBIO()
    io.set_structure(renumbered_structure)
    io.save(str(output_file))
    
    print(f"✓ Successfully wrote renumbered structure")
    
    # Summary
    print("\n" + "="*60)
    print("SUMMARY")
    print("="*60)
    for line in alignment_summary:
        print(line)
    print(f"\n✓ Output saved to: {output_file}")


if __name__ == "__main__":
    main()
