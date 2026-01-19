"""
PyMOL Visualization Script for TCR RMSD Analysis

This script visualizes the alignment between a designed TCR backbone and an
experimental/predicted structure. Run this script directly in PyMOL:
    run /path/to/visualize_rmsd.py

Configure the parameters in the CONFIGURATION section below before running.
"""

from pymol import cmd, stored

# =============================================================================
# CONFIGURATION - Edit these parameters before running
# =============================================================================

# File paths (use absolute paths or paths relative to PyMOL's working directory)
DESIGN_PDB = "/home/ema/Programming/tcr/experiments/final_predictions/5euo_hybrid_with_8gon_0_imgt/backbone.pdb"
REFERENCE_PDB = "/home/ema/Programming/tcr/data/stcrdab/imgt/5euo.pdb"

# Chain IDs
DESIGN_ALPHA_CHAIN = "L"    # Alpha chain in design
DESIGN_BETA_CHAIN = "H"     # Beta chain in design
REF_ALPHA_CHAIN = "G"       # Alpha chain in reference
REF_BETA_CHAIN = "H"        # Beta chain in reference

# Alignment strategy: "alpha", "beta", or "both"
ALIGNMENT_STRATEGY = "both"

# =============================================================================
# IMGT numbering definitions
# =============================================================================

FW_RANGES = [(1, 26), (39, 55), (66, 104), (118, 128)]
CDR_RANGES = [(27, 38), (56, 65), (105, 117)]

# CDR names for labeling
CDR_NAMES = {
    (27, 38): "CDR1",
    (56, 65): "CDR2", 
    (105, 117): "CDR3"
}

# =============================================================================
# Helper functions
# =============================================================================

def make_resi_selection(ranges):
    """Convert list of (start, end) tuples to PyMOL resi selection string."""
    parts = [f"resi {start}-{end}" for start, end in ranges]
    return "(" + " or ".join(parts) + ")"


def get_ca_residue_numbers(selection):
    """Get a set of residue numbers for CA atoms in a selection."""
    stored.resi_list = []
    cmd.iterate(f"{selection} and name CA", "stored.resi_list.append(resi)")
    return set(int(r) for r in stored.resi_list if r.lstrip('-').isdigit())


def make_common_resi_selection(resi_set):
    """Create a PyMOL selection string from a set of residue numbers."""
    if not resi_set:
        return None
    resi_list = sorted(resi_set)
    return "resi " + "+".join(str(r) for r in resi_list)


def calculate_rmsd_on_common(sel1, sel2, region_sel):
    """Calculate RMSD on common residues between two selections."""
    resi1 = get_ca_residue_numbers(f"{sel1} and {region_sel}")
    resi2 = get_ca_residue_numbers(f"{sel2} and {region_sel}")
    common = resi1 & resi2
    
    if not common:
        return None, 0
    
    common_sel = make_common_resi_selection(common)
    try:
        rmsd = cmd.rms_cur(
            f"{sel1} and ({common_sel}) and name CA",
            f"{sel2} and ({common_sel}) and name CA",
            matchmaker=-1
        )
        return rmsd, len(common)
    except:
        return None, 0


# =============================================================================
# Main visualization function
# =============================================================================

def visualize_tcr_rmsd():
    """Main function to load, align, and visualize TCR structures."""
    
    # Clear everything
    cmd.delete("all")
    cmd.reset()
    
    print("\n" + "="*70)
    print("TCR RMSD Visualization")
    print("="*70)
    
    # Load structures
    print(f"\nLoading design: {DESIGN_PDB}")
    cmd.load(DESIGN_PDB, "design")
    
    print(f"Loading reference: {REFERENCE_PDB}")
    cmd.load(REFERENCE_PDB, "reference")
    
    # Extract only the TCR chains we care about
    cmd.create("design_tcr", f"design and (chain {DESIGN_ALPHA_CHAIN} or chain {DESIGN_BETA_CHAIN})")
    cmd.create("ref_tcr", f"reference and (chain {REF_ALPHA_CHAIN} or chain {REF_BETA_CHAIN})")
    
    # Delete original full structures to clean up
    cmd.delete("design")
    cmd.delete("reference")
    
    # Build selection strings
    fw_sel = make_resi_selection(FW_RANGES)
    cdr_sel = make_resi_selection(CDR_RANGES)
    
    # Perform alignment based on strategy
    print(f"\nAlignment strategy: {ALIGNMENT_STRATEGY.upper()}")
    
    if ALIGNMENT_STRATEGY == "alpha":
        # Align on alpha chain framework
        align_sel_design = f"design_tcr and chain {DESIGN_ALPHA_CHAIN} and {fw_sel} and name CA"
        align_sel_ref = f"ref_tcr and chain {REF_ALPHA_CHAIN} and {fw_sel} and name CA"
        strategy_name = "Alpha Framework"
        
    elif ALIGNMENT_STRATEGY == "beta":
        # Align on beta chain framework
        align_sel_design = f"design_tcr and chain {DESIGN_BETA_CHAIN} and {fw_sel} and name CA"
        align_sel_ref = f"ref_tcr and chain {REF_BETA_CHAIN} and {fw_sel} and name CA"
        strategy_name = "Beta Framework"
        
    else:  # both
        # Align on both chains framework
        align_sel_design = f"design_tcr and (chain {DESIGN_ALPHA_CHAIN} or chain {DESIGN_BETA_CHAIN}) and {fw_sel} and name CA"
        align_sel_ref = f"ref_tcr and (chain {REF_ALPHA_CHAIN} or chain {REF_BETA_CHAIN}) and {fw_sel} and name CA"
        strategy_name = "Both Frameworks"
    
    # Perform alignment
    try:
        align_result = cmd.align(align_sel_ref, align_sel_design)
        print(f"Alignment RMSD ({strategy_name}): {align_result[0]:.3f} Å")
    except Exception as e:
        print(f"ERROR during alignment: {e}")
        return
    
    # Calculate CDR RMSD for each chain
    print("\n" + "-"*50)
    print("CDR RMSD Results:")
    print("-"*50)
    
    # Create temporary unified chain objects for RMSD calculation
    cmd.create("design_alpha_tmp", f"design_tcr and chain {DESIGN_ALPHA_CHAIN}")
    cmd.alter("design_alpha_tmp", "chain='X'")
    cmd.create("ref_alpha_tmp", f"ref_tcr and chain {REF_ALPHA_CHAIN}")
    cmd.alter("ref_alpha_tmp", "chain='X'")
    
    alpha_rmsd, alpha_n = calculate_rmsd_on_common("ref_alpha_tmp", "design_alpha_tmp", cdr_sel)
    if alpha_rmsd is not None:
        print(f"  Alpha chain CDR RMSD: {alpha_rmsd:.3f} Å ({alpha_n} residues)")
    else:
        print(f"  Alpha chain CDR RMSD: N/A (no common residues)")
    
    cmd.create("design_beta_tmp", f"design_tcr and chain {DESIGN_BETA_CHAIN}")
    cmd.alter("design_beta_tmp", "chain='X'")
    cmd.create("ref_beta_tmp", f"ref_tcr and chain {REF_BETA_CHAIN}")
    cmd.alter("ref_beta_tmp", "chain='X'")
    
    beta_rmsd, beta_n = calculate_rmsd_on_common("ref_beta_tmp", "design_beta_tmp", cdr_sel)
    if beta_rmsd is not None:
        print(f"  Beta chain CDR RMSD:  {beta_rmsd:.3f} Å ({beta_n} residues)")
    else:
        print(f"  Beta chain CDR RMSD:  N/A (no common residues)")
    
    # Clean up temporary objects
    cmd.delete("design_alpha_tmp")
    cmd.delete("ref_alpha_tmp")
    cmd.delete("design_beta_tmp")
    cmd.delete("ref_beta_tmp")
    
    # ==========================================================================
    # Visualization setup
    # ==========================================================================
    
    print("\n" + "-"*50)
    print("Setting up visualization...")
    print("-"*50)
    
    # Hide everything first
    cmd.hide("everything")
    
    # Show cartoon representation
    cmd.show("cartoon", "design_tcr")
    cmd.show("cartoon", "ref_tcr")
    
    # Color scheme:
    # Design: cyan (framework) / blue (CDR)
    # Reference: orange (framework) / red (CDR)
    
    # Design coloring
    cmd.color("cyan", f"design_tcr and {fw_sel}")
    cmd.color("blue", f"design_tcr and {cdr_sel}")
    
    # Reference coloring  
    cmd.color("orange", f"ref_tcr and {fw_sel}")
    cmd.color("red", f"ref_tcr and {cdr_sel}")
    
    # Make design slightly transparent to see overlap
    cmd.set("cartoon_transparency", 0.3, "design_tcr")
    
    # Create named selections for easy access
    cmd.select("design_alpha", f"design_tcr and chain {DESIGN_ALPHA_CHAIN}")
    cmd.select("design_beta", f"design_tcr and chain {DESIGN_BETA_CHAIN}")
    cmd.select("ref_alpha", f"ref_tcr and chain {REF_ALPHA_CHAIN}")
    cmd.select("ref_beta", f"ref_tcr and chain {REF_BETA_CHAIN}")
    
    # Create CDR selections
    cmd.select("design_CDRs", f"design_tcr and {cdr_sel}")
    cmd.select("ref_CDRs", f"ref_tcr and {cdr_sel}")
    
    # Create individual CDR selections for each chain
    for (start, end), name in CDR_NAMES.items():
        cmd.select(f"design_alpha_{name}", f"design_tcr and chain {DESIGN_ALPHA_CHAIN} and resi {start}-{end}")
        cmd.select(f"design_beta_{name}", f"design_tcr and chain {DESIGN_BETA_CHAIN} and resi {start}-{end}")
        cmd.select(f"ref_alpha_{name}", f"ref_tcr and chain {REF_ALPHA_CHAIN} and resi {start}-{end}")
        cmd.select(f"ref_beta_{name}", f"ref_tcr and chain {REF_BETA_CHAIN} and resi {start}-{end}")
    
    # Deselect all
    cmd.deselect()
    
    # Set nice viewing parameters
    cmd.bg_color("white")
    cmd.set("ray_shadow", 0)
    cmd.set("specular", 0.2)
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_smooth_loops", 1)
    
    # Center and zoom on the structures
    cmd.center("design_tcr or ref_tcr")
    cmd.zoom("design_tcr or ref_tcr", buffer=5)
    
    # Orient for a nice view
    cmd.orient("design_tcr or ref_tcr")
    
    print("\n" + "="*70)
    print("Visualization complete!")
    print("="*70)
    print("\nColor scheme:")
    print("  Design:    Cyan (framework) / Blue (CDR)")
    print("  Reference: Orange (framework) / Red (CDR)")
    print("\nUseful selections created:")
    print("  design_tcr, ref_tcr - Full TCR structures")
    print("  design_alpha, design_beta - Design chains")
    print("  ref_alpha, ref_beta - Reference chains")
    print("  design_CDRs, ref_CDRs - All CDR regions")
    print("  design_alpha_CDR1, design_alpha_CDR2, design_alpha_CDR3 - Individual CDRs")
    print("  (similar for beta and reference)")
    print("\nTips:")
    print("  - Type 'zoom design_CDRs' to focus on CDR regions")
    print("  - Type 'show sticks, design_CDRs' to show CDR sidechains")
    print("  - Type 'set cartoon_transparency, 0, design_tcr' to make design opaque")
    print("="*70 + "\n")


# =============================================================================
# Run the visualization
# =============================================================================

visualize_tcr_rmsd()
