#!/usr/bin/env python3
"""
Script to separate T chain atoms from a PDB file while keeping H and L chains and remarks intact.
The T chain atoms will be extracted to a separate file, and the remaining content (H/L chains + remarks)
will be saved to another file.
"""

import sys
import os

def split_pdb_file(input_file):
    """
    Split PDB file into T chain atoms and remaining content (H/L chains + remarks).
    
    Args:
        input_file (str): Path to input PDB file
    
    Returns:
        tuple: (t_chain_file, remaining_file) paths
    """
    
    # Define output file names
    base_name = os.path.splitext(input_file)[0]
    t_chain_file = f"{base_name}_T_chain.pdb"
    remaining_file = f"{base_name}_HL_chains.pdb"
    
    t_atoms = []
    remaining_content = []
    
    print(f"Processing {input_file}...")
    
    with open(input_file, 'r') as f:
        for line_num, line in enumerate(f, 1):
            line = line.rstrip('\n')

            # Identify record type and chain ID using fixed PDB columns.
            # PDB fixed-width columns (1-based):
            # - Record name at cols 1-6 (e.g., ATOM , HETATM, ANISOU, TER)
            # - Chain identifier at col 22
            record_name = line[0:6]
            chain_id = line[21:22] if len(line) >= 22 else ''

            if record_name in ('ATOM  ', 'HETATM', 'ANISOU', 'TER   '):
                if chain_id == 'T':
                    t_atoms.append(line)
                else:
                    remaining_content.append(line)
            else:
                # Keep non-coordinate records (REMARKs, headers, etc.) with H/L
                remaining_content.append(line)
    
    # Write T chain atoms to separate file
    print(f"Writing {len(t_atoms)} T chain atoms to {t_chain_file}")
    with open(t_chain_file, 'w') as f:
        for atom_line in t_atoms:
            f.write(atom_line + '\n')
    
    # Write remaining content (H/L chains + remarks) to separate file
    print(f"Writing remaining content to {remaining_file}")
    with open(remaining_file, 'w') as f:
        for line in remaining_content:
            f.write(line + '\n')
    
    print(f"Successfully split PDB file:")
    print(f"  - T chain atoms: {t_chain_file}")
    print(f"  - H/L chains + remarks: {remaining_file}")
    
    return t_chain_file, remaining_file

def main():
    """Main function to handle command line arguments."""
    
    if len(sys.argv) != 2:
        print("Usage: python split_target_from_h_l_chains.py <input_pdb_file>")
        print("Example: python split_target_from_h_l_chains.py 3mv9_hlt.pdb")
        sys.exit(1)
    
    input_file = sys.argv[1]
    
    if not os.path.exists(input_file):
        print(f"Error: File '{input_file}' not found.")
        sys.exit(1)
    
    try:
        t_chain_file, remaining_file = split_pdb_file(input_file)
        print("\nSplit completed successfully!")
        
    except Exception as e:
        print(f"Error processing file: {e}")
        sys.exit(1)

if __name__ == "__main__":
    main()
