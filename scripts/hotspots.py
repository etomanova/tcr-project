import pymol
from pymol import cmd, stored

def find_interface_residues(pdb_file, target_chain='T', binder_chain='L', distance=3.0):
    """
    Load a PDB file and find residues on chain1 that are within 
    distance of non-hydrogen atoms in chain2.
    
    Args:
        pdb_file: Path to PDB file
        target_chain: Chain to find interface residues on (default: 'T')
        binder_chain: Chain to measure distance from (default: 'L')
        distance: Distance cutoff in Angstroms (default: 3.0)
    """
    # Load the structure
    cmd.load(pdb_file)
    
    # Create selection for interface residues
    selection_name = f"interface_{target_chain}"
    cmd.select(selection_name, 
               f"chain {target_chain} and byres ((chain {binder_chain} and not hydro) around {distance})")
    
    # Get the residues
    stored.residues = []
    cmd.iterate(selection_name, 
                "stored.residues.append((chain, resi, resn))")
    
    # Get unique residues (sorted)
    unique_residues = sorted(set(stored.residues))
    
    # Print results
    print(f"\nResidues on chain {target_chain} within {distance}Å of chain {binder_chain}:")
    print(f"Total: {len(unique_residues)} residues\n")
    
    for chain, resi, resn in unique_residues:
        print(f"Chain {target_chain}: {resn} {resi}")
    
    # Visualize (optional)
    # cmd.show("sticks", selection_name)
    # cmd.color("yellow", selection_name)
    
    return unique_residues

# Usage example:
if __name__ == "__main__":
    pymol.finish_launching(['pymol', '-c'])
    residues = find_interface_residues("/home/ema/Programming/tcr/hybrid_renum.pdb", target_chain='T', binder_chain='L', distance=5.0)
    print(residues)
