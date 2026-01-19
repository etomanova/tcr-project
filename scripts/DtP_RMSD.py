"""
Design-to-Prediction RMSD

This script calculates the RMSD between the RFDiffusion designed backbone 
and the AlphaFold model from the sequence predicted for the backbone by ProteinMPNN.

The structures are aligned on framework regions (IMGT numbering), and the RMSD is calculated on the CDR regions.
The RMSD is calculated for both chains separately (alpha and beta).

Three alignment strategies are used:
1. Align on alpha chain FW only
2. Align on beta chain FW only
3. Align on both chains FW
"""

import argparse
import csv
import os
import pymol
from pymol import cmd

# IMGT numbering definitions for TCR
# Framework regions: 1-26, 39-55, 66-104, 118-128
# CDR regions: CDR1 (27-38), CDR2 (56-65), CDR3 (105-117)
FW_RANGES = [(1, 26), (39, 55), (66, 104), (118, 128)]
CDR_RANGES = [(27, 38), (56, 65), (105, 117)]


def make_resi_selection(ranges):
    """Convert list of (start, end) tuples to PyMOL resi selection string."""
    parts = [f"resi {start}-{end}" for start, end in ranges]
    return "(" + " or ".join(parts) + ")"


def get_ca_residue_numbers(selection):
    """Get a set of residue numbers for CA atoms in a selection."""
    stored_resi = []
    cmd.iterate(f"{selection} and name CA", "stored_resi.append(resi)", space={'stored_resi': stored_resi})
    return set(int(r) for r in stored_resi if r.lstrip('-').isdigit())


def make_common_resi_selection(resi_set):
    """Create a PyMOL selection string from a set of residue numbers."""
    if not resi_set:
        return None
    resi_list = sorted(resi_set)
    return "resi " + "+".join(str(r) for r in resi_list)


def calculate_rmsd_on_common_residues(sel1, sel2, cdr_sel):
    """
    Calculate RMSD between two selections on their common CDR residues.
    
    Returns:
        tuple: (rmsd_value, num_common_residues) or (None, 0) if no common residues
    """
    # Get residues present in each selection within CDR regions
    resi1 = get_ca_residue_numbers(f"{sel1} and {cdr_sel}")
    resi2 = get_ca_residue_numbers(f"{sel2} and {cdr_sel}")
    
    # Find common residues
    common_resi = resi1 & resi2
    
    if not common_resi:
        print(f"  WARNING: No common CDR residues found")
        print(f"    Selection 1 has residues: {sorted(resi1)}")
        print(f"    Selection 2 has residues: {sorted(resi2)}")
        return None, 0
    
    if len(resi1) != len(resi2):
        only_in_pred = resi1 - resi2  # residues in prediction but not design
        only_in_design = resi2 - resi1  # residues in design but not prediction
        if only_in_pred:
            print(f"  Note: Residues {sorted(only_in_pred)} only in prediction (not in design)")
        if only_in_design:
            print(f"  Note: Residues {sorted(only_in_design)} only in design (not in prediction)")
    
    # Create selection for common residues only
    common_sel = make_common_resi_selection(common_resi)
    
    try:
        rmsd = cmd.rms_cur(
            f"{sel1} and ({common_sel}) and name CA",
            f"{sel2} and ({common_sel}) and name CA",
            matchmaker=-1
        )
        return rmsd, len(common_resi)
    except Exception as e:
        print(f"  ERROR calculating RMSD: {e}")
        return None, 0


def calculate_dtp_rmsd(design_pdb, prediction_pdb, design_alpha, design_beta, pred_alpha, pred_beta):
    """
    Calculate Design-to-Prediction RMSD with three alignment strategies.
    
    Args:
        design_pdb: Path to the designed structure (RFDiffusion output)
        prediction_pdb: Path to the predicted structure (AlphaFold prediction)
        design_alpha: Chain ID for alpha chain in design
        design_beta: Chain ID for beta chain in design
        pred_alpha: Chain ID for alpha chain in prediction
        pred_beta: Chain ID for beta chain in prediction
    
    Returns:
        Dictionary with RMSD results for each alignment strategy
    """
    # Clear any existing objects
    cmd.delete("all")
    
    # Load structures
    cmd.load(design_pdb, "design")
    cmd.load(prediction_pdb, "prediction")
    
    # Build selection strings
    fw_sel = make_resi_selection(FW_RANGES)
    cdr_sel = make_resi_selection(CDR_RANGES)
    
    results = {}
    
    # Strategy 1: Align on alpha chain FW only
    print("\n" + "="*60)
    print("Strategy 1: Align on ALPHA chain framework")
    print("="*60)
    
    # Create temporary objects with unified chain names for alignment
    cmd.create("design_alpha_tmp", f"design and chain {design_alpha}")
    cmd.alter("design_alpha_tmp", "chain='X'")
    cmd.create("pred_alpha_tmp", f"prediction and chain {pred_alpha}")
    cmd.alter("pred_alpha_tmp", "chain='X'")
    
    # Check if we have atoms to align
    design_fw_count = cmd.count_atoms(f"design_alpha_tmp and {fw_sel} and name CA")
    pred_fw_count = cmd.count_atoms(f"pred_alpha_tmp and {fw_sel} and name CA")
    
    if design_fw_count == 0 or pred_fw_count == 0:
        print(f"  ERROR: No FW atoms found (design: {design_fw_count}, pred: {pred_fw_count})")
        results["align_alpha_fw"] = {
            "alignment_rmsd": None,
            "alpha_cdr_rmsd": None,
            "beta_cdr_rmsd": None,
            "alpha_cdr_n_residues": 0,
            "beta_cdr_n_residues": 0
        }
    else:
        try:
            align_result = cmd.align(
                f"pred_alpha_tmp and {fw_sel} and name CA",
                f"design_alpha_tmp and {fw_sel} and name CA"
            )
            print(f"Alignment RMSD (alpha FW): {align_result[0]:.3f} Å")
            
            # Apply the same transformation to the full prediction structure
            cmd.matrix_copy("pred_alpha_tmp", "prediction")
            
            # Alpha chain CDR RMSD
            cmd.create("design_alpha_cdr", f"design and chain {design_alpha}")
            cmd.alter("design_alpha_cdr", "chain='X'")
            cmd.create("pred_alpha_cdr", f"prediction and chain {pred_alpha}")
            cmd.alter("pred_alpha_cdr", "chain='X'")
            
            print("Computing Alpha CDR RMSD...")
            alpha_cdr_rmsd, alpha_n = calculate_rmsd_on_common_residues(
                "pred_alpha_cdr", "design_alpha_cdr", cdr_sel
            )
            if alpha_cdr_rmsd is not None:
                print(f"Alpha chain CDR RMSD: {alpha_cdr_rmsd:.3f} Å ({alpha_n} residues)")
            else:
                print(f"Alpha chain CDR RMSD: N/A (no common residues)")
            
            # Beta chain CDR RMSD
            cmd.create("design_beta_cdr", f"design and chain {design_beta}")
            cmd.alter("design_beta_cdr", "chain='X'")
            cmd.create("pred_beta_cdr", f"prediction and chain {pred_beta}")
            cmd.alter("pred_beta_cdr", "chain='X'")
            
            print("Computing Beta CDR RMSD...")
            beta_cdr_rmsd, beta_n = calculate_rmsd_on_common_residues(
                "pred_beta_cdr", "design_beta_cdr", cdr_sel
            )
            if beta_cdr_rmsd is not None:
                print(f"Beta chain CDR RMSD: {beta_cdr_rmsd:.3f} Å ({beta_n} residues)")
            else:
                print(f"Beta chain CDR RMSD: N/A (no common residues)")
            
            results["align_alpha_fw"] = {
                "alignment_rmsd": align_result[0],
                "alpha_cdr_rmsd": alpha_cdr_rmsd,
                "beta_cdr_rmsd": beta_cdr_rmsd,
                "alpha_cdr_n_residues": alpha_n,
                "beta_cdr_n_residues": beta_n
            }
            
            # Clean up temporary objects
            cmd.delete("design_alpha_cdr")
            cmd.delete("pred_alpha_cdr")
            cmd.delete("design_beta_cdr")
            cmd.delete("pred_beta_cdr")
            
        except Exception as e:
            print(f"  ERROR during alignment: {e}")
            results["align_alpha_fw"] = {
                "alignment_rmsd": None,
                "alpha_cdr_rmsd": None,
                "beta_cdr_rmsd": None,
                "alpha_cdr_n_residues": 0,
                "beta_cdr_n_residues": 0
            }
    
    cmd.delete("design_alpha_tmp")
    cmd.delete("pred_alpha_tmp")
    
    # Strategy 2: Align on beta chain FW only
    print("\n" + "="*60)
    print("Strategy 2: Align on BETA chain framework")
    print("="*60)
    
    # Reset positions - reload structures
    cmd.delete("design")
    cmd.delete("prediction")
    cmd.load(design_pdb, "design_s2")
    cmd.load(prediction_pdb, "prediction_s2")
    
    cmd.create("design_beta_tmp", f"design_s2 and chain {design_beta}")
    cmd.alter("design_beta_tmp", "chain='X'")
    cmd.create("pred_beta_tmp", f"prediction_s2 and chain {pred_beta}")
    cmd.alter("pred_beta_tmp", "chain='X'")
    
    design_fw_count = cmd.count_atoms(f"design_beta_tmp and {fw_sel} and name CA")
    pred_fw_count = cmd.count_atoms(f"pred_beta_tmp and {fw_sel} and name CA")
    
    if design_fw_count == 0 or pred_fw_count == 0:
        print(f"  ERROR: No FW atoms found (design: {design_fw_count}, pred: {pred_fw_count})")
        results["align_beta_fw"] = {
            "alignment_rmsd": None,
            "alpha_cdr_rmsd": None,
            "beta_cdr_rmsd": None,
            "alpha_cdr_n_residues": 0,
            "beta_cdr_n_residues": 0
        }
    else:
        try:
            align_result = cmd.align(
                f"pred_beta_tmp and {fw_sel} and name CA",
                f"design_beta_tmp and {fw_sel} and name CA"
            )
            print(f"Alignment RMSD (beta FW): {align_result[0]:.3f} Å")
            
            cmd.matrix_copy("pred_beta_tmp", "prediction_s2")
            
            # Alpha chain CDR RMSD
            cmd.create("design_alpha_cdr", f"design_s2 and chain {design_alpha}")
            cmd.alter("design_alpha_cdr", "chain='X'")
            cmd.create("pred_alpha_cdr", f"prediction_s2 and chain {pred_alpha}")
            cmd.alter("pred_alpha_cdr", "chain='X'")
            
            print("Computing Alpha CDR RMSD...")
            alpha_cdr_rmsd, alpha_n = calculate_rmsd_on_common_residues(
                "pred_alpha_cdr", "design_alpha_cdr", cdr_sel
            )
            if alpha_cdr_rmsd is not None:
                print(f"Alpha chain CDR RMSD: {alpha_cdr_rmsd:.3f} Å ({alpha_n} residues)")
            else:
                print(f"Alpha chain CDR RMSD: N/A (no common residues)")
            
            # Beta chain CDR RMSD
            cmd.create("design_beta_cdr", f"design_s2 and chain {design_beta}")
            cmd.alter("design_beta_cdr", "chain='X'")
            cmd.create("pred_beta_cdr", f"prediction_s2 and chain {pred_beta}")
            cmd.alter("pred_beta_cdr", "chain='X'")
            
            print("Computing Beta CDR RMSD...")
            beta_cdr_rmsd, beta_n = calculate_rmsd_on_common_residues(
                "pred_beta_cdr", "design_beta_cdr", cdr_sel
            )
            if beta_cdr_rmsd is not None:
                print(f"Beta chain CDR RMSD: {beta_cdr_rmsd:.3f} Å ({beta_n} residues)")
            else:
                print(f"Beta chain CDR RMSD: N/A (no common residues)")
            
            results["align_beta_fw"] = {
                "alignment_rmsd": align_result[0],
                "alpha_cdr_rmsd": alpha_cdr_rmsd,
                "beta_cdr_rmsd": beta_cdr_rmsd,
                "alpha_cdr_n_residues": alpha_n,
                "beta_cdr_n_residues": beta_n
            }
            
            cmd.delete("design_alpha_cdr")
            cmd.delete("pred_alpha_cdr")
            cmd.delete("design_beta_cdr")
            cmd.delete("pred_beta_cdr")
            
        except Exception as e:
            print(f"  ERROR during alignment: {e}")
            results["align_beta_fw"] = {
                "alignment_rmsd": None,
                "alpha_cdr_rmsd": None,
                "beta_cdr_rmsd": None,
                "alpha_cdr_n_residues": 0,
                "beta_cdr_n_residues": 0
            }
    
    cmd.delete("design_beta_tmp")
    cmd.delete("pred_beta_tmp")
    cmd.delete("design_s2")
    cmd.delete("prediction_s2")
    
    # Strategy 3: Align on both chains FW
    print("\n" + "="*60)
    print("Strategy 3: Align on BOTH chains framework")
    print("="*60)
    
    # Reset positions - reload structures
    cmd.load(design_pdb, "design_s3")
    cmd.load(prediction_pdb, "prediction_s3")
    
    # Create combined objects with unified chain names
    # Alpha as chain A, Beta as chain B
    cmd.create("design_both_tmp", f"design_s3 and (chain {design_alpha} or chain {design_beta})")
    cmd.alter(f"design_both_tmp and chain {design_alpha}", "chain='A'")
    cmd.alter(f"design_both_tmp and chain {design_beta}", "chain='B'")
    
    cmd.create("pred_both_tmp", f"prediction_s3 and (chain {pred_alpha} or chain {pred_beta})")
    cmd.alter(f"pred_both_tmp and chain {pred_alpha}", "chain='A'")
    cmd.alter(f"pred_both_tmp and chain {pred_beta}", "chain='B'")
    
    design_fw_count = cmd.count_atoms(f"design_both_tmp and {fw_sel} and name CA")
    pred_fw_count = cmd.count_atoms(f"pred_both_tmp and {fw_sel} and name CA")
    
    if design_fw_count == 0 or pred_fw_count == 0:
        print(f"  ERROR: No FW atoms found (design: {design_fw_count}, pred: {pred_fw_count})")
        results["align_both_fw"] = {
            "alignment_rmsd": None,
            "alpha_cdr_rmsd": None,
            "beta_cdr_rmsd": None,
            "alpha_cdr_n_residues": 0,
            "beta_cdr_n_residues": 0
        }
    else:
        try:
            align_result = cmd.align(
                f"pred_both_tmp and {fw_sel} and name CA",
                f"design_both_tmp and {fw_sel} and name CA"
            )
            print(f"Alignment RMSD (both FW): {align_result[0]:.3f} Å")
            
            # Calculate CDR RMSD for each chain (already aligned)
            print("Computing Alpha CDR RMSD...")
            alpha_cdr_rmsd, alpha_n = calculate_rmsd_on_common_residues(
                "pred_both_tmp and chain A", "design_both_tmp and chain A", cdr_sel
            )
            if alpha_cdr_rmsd is not None:
                print(f"Alpha chain CDR RMSD: {alpha_cdr_rmsd:.3f} Å ({alpha_n} residues)")
            else:
                print(f"Alpha chain CDR RMSD: N/A (no common residues)")
            
            print("Computing Beta CDR RMSD...")
            beta_cdr_rmsd, beta_n = calculate_rmsd_on_common_residues(
                "pred_both_tmp and chain B", "design_both_tmp and chain B", cdr_sel
            )
            if beta_cdr_rmsd is not None:
                print(f"Beta chain CDR RMSD: {beta_cdr_rmsd:.3f} Å ({beta_n} residues)")
            else:
                print(f"Beta chain CDR RMSD: N/A (no common residues)")
            
            results["align_both_fw"] = {
                "alignment_rmsd": align_result[0],
                "alpha_cdr_rmsd": alpha_cdr_rmsd,
                "beta_cdr_rmsd": beta_cdr_rmsd,
                "alpha_cdr_n_residues": alpha_n,
                "beta_cdr_n_residues": beta_n
            }
            
        except Exception as e:
            print(f"  ERROR during alignment: {e}")
            results["align_both_fw"] = {
                "alignment_rmsd": None,
                "alpha_cdr_rmsd": None,
                "beta_cdr_rmsd": None,
                "alpha_cdr_n_residues": 0,
                "beta_cdr_n_residues": 0
            }
    
    # Clean up
    cmd.delete("all")
    
    return results


def print_summary(results):
    """Print a summary table of results."""
    print("\n" + "="*60)
    print("SUMMARY")
    print("="*60)
    print(f"{'Alignment Strategy':<25} {'Alpha CDR':<12} {'Beta CDR':<12}")
    print("-"*60)
    
    for strategy, data in results.items():
        strategy_name = strategy.replace("align_", "").replace("_", " ").title()
        alpha_str = f"{data['alpha_cdr_rmsd']:.3f}" if data['alpha_cdr_rmsd'] is not None else "N/A"
        beta_str = f"{data['beta_cdr_rmsd']:.3f}" if data['beta_cdr_rmsd'] is not None else "N/A"
        print(f"{strategy_name:<25} {alpha_str:<12} {beta_str:<12}")


def save_to_csv(results, name, output_dir, csv_file):
    """Save results to a CSV file."""
    os.makedirs(output_dir, exist_ok=True)
    
    def safe_value(v):
        return v if v is not None else ""
    
    csv_row = {
        'name': name,
        'align_alpha_fw_cdr_alpha_rmsd': safe_value(results['align_alpha_fw']['alpha_cdr_rmsd']),
        'align_alpha_fw_cdr_beta_rmsd': safe_value(results['align_alpha_fw']['beta_cdr_rmsd']),
        'align_alpha_fw_cdr_alpha_n': results['align_alpha_fw']['alpha_cdr_n_residues'],
        'align_alpha_fw_cdr_beta_n': results['align_alpha_fw']['beta_cdr_n_residues'],
        'align_beta_fw_cdr_alpha_rmsd': safe_value(results['align_beta_fw']['alpha_cdr_rmsd']),
        'align_beta_fw_cdr_beta_rmsd': safe_value(results['align_beta_fw']['beta_cdr_rmsd']),
        'align_beta_fw_cdr_alpha_n': results['align_beta_fw']['alpha_cdr_n_residues'],
        'align_beta_fw_cdr_beta_n': results['align_beta_fw']['beta_cdr_n_residues'],
        'align_both_fw_cdr_alpha_rmsd': safe_value(results['align_both_fw']['alpha_cdr_rmsd']),
        'align_both_fw_cdr_beta_rmsd': safe_value(results['align_both_fw']['beta_cdr_rmsd']),
        'align_both_fw_cdr_alpha_n': results['align_both_fw']['alpha_cdr_n_residues'],
        'align_both_fw_cdr_beta_n': results['align_both_fw']['beta_cdr_n_residues'],
    }
    
    csv_path = os.path.join(output_dir, csv_file)
    file_exists = os.path.exists(csv_path)
    
    with open(csv_path, 'a', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=csv_row.keys())
        if not file_exists:
            writer.writeheader()
        writer.writerow(csv_row)
    
    print(f"Results appended to {csv_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Calculate Design-to-Prediction RMSD for TCR structures"
    )
    parser.add_argument(
        "--design", "-d",
        required=True,
        help="Path to the designed structure (RFDiffusion output)"
    )
    parser.add_argument(
        "--prediction", "-p",
        required=True,
        help="Path to the predicted structure (AlphaFold prediction)"
    )
    parser.add_argument(
        "--design_chains", "-dc",
        default="L,H",
        help="Chain IDs for alpha,beta in design (e.g., 'A,B')"
    )
    parser.add_argument(
        "--pred_chains", "-pc",
        default="E,D",
        help="Chain IDs for alpha,beta in prediction (e.g., 'A,B')"
    )
    parser.add_argument(
        "--name", "-n",
        default="sample",
        help="Name/identifier for this sample"
    )
    parser.add_argument(
        "--output_dir", "-o",
        default="./",
        help="Path to the output directory for CSV"
    )
    parser.add_argument(
        "--save_results", "-s",
        action="store_true",
        help="Save the results to a CSV file"
    )
    parser.add_argument(
        "--csv_file", "-c",
        default="dtp_rmsd_results.csv",
        help="CSV filename to append results to"
    )
    
    args = parser.parse_args()
    
    # Parse chain IDs
    design_alpha, design_beta = args.design_chains.split(",")
    pred_alpha, pred_beta = args.pred_chains.split(",")
    
    # Initialize PyMOL in command-line mode (no GUI)
    pymol.finish_launching(['pymol', '-c', '-q'])
    
    # Calculate RMSD
    results = calculate_dtp_rmsd(
        args.design,
        args.prediction,
        design_alpha.strip(),
        design_beta.strip(),
        pred_alpha.strip(),
        pred_beta.strip()
    )
    
    # Print summary
    print_summary(results)
    
    # Save to CSV if requested
    if args.save_results:
        save_to_csv(results, args.name, args.output_dir, args.csv_file)


if __name__ == "__main__":
    main()
