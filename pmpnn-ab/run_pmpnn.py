#!/usr/bin/env python3
import argparse
import os
import subprocess
import sys
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(
        description="Run ProteinMPNN with Docker",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Example:
  %(prog)s -i output/tcr/rfdiffusion/0.pdb -c L -p
        """
    )
    
    # Required arguments
    parser.add_argument(
        "-i", "--pdb_path_in",
        required=True,
        help="Path to input PDB file"
    )
    parser.add_argument(
        "-c", "--pdb_path_chains",
        required=True,
        help="Chain identifier (e.g., 'L')"
    )
    
    # Optional arguments
    parser.add_argument(
        "-p", "--save_probs",
        action="store_true",
        help="Save probabilities (flag): will save npz file"
    )
    parser.add_argument(
        "-f", "--fix_non_loops",
        action="store_true",
        help="Fix non-loops (flag): Only loops will be designed (4+ consecutive Gs)"
    )
    parser.add_argument(
        "-o", "--out_folder",
        default="./outputs",
        help="Output folder path (default: ./outputs)"
    )
    parser.add_argument(
        "-n", "--fixed_filename",
        default="fixed_positions.jsonl",
        help="Path to JSONL file with fixed positions (default: fixed_positions.jsonl)"
    )
    parser.add_argument(
        "-b", "--build_image",
        action="store_true",
        help="Build Docker image before running"
    )
    
    args = parser.parse_args()
    
    # Get script directory (where the Docker files and scripts are located)
    script_dir = os.path.dirname(os.path.abspath(__file__))
    
    # Check if input PDB file exists
    if not os.path.isfile(args.pdb_path_in):
        print(f"Error: PDB file '{args.pdb_path_in}' not found", file=sys.stderr)
        sys.exit(1)
    
    # Extract fixed positions if requested
    if args.fix_non_loops:
        print(f"Extracting fixed positions from {args.pdb_path_in}, saving to {args.fixed_filename}")
        print(subprocess.check_output(["which", "python3"]).decode().strip())
        print(os.getlogin())
        
        extract_script = os.path.join(script_dir, "extract_fixed_positions.py")
        try:
            subprocess.run(
                [
                    "python3", extract_script,
                    "--pdb_path", args.pdb_path_in,
                    "--chains", args.pdb_path_chains,
                    "--output", args.fixed_filename
                ],
                check=True
            )
        except subprocess.CalledProcessError as e:
            print(f"Error extracting fixed positions: {e}", file=sys.stderr)
            sys.exit(1)
    
    # Get absolute paths
    abs_pdb_path = os.path.abspath(args.pdb_path_in)
    pdb_filename = os.path.basename(args.pdb_path_in)
    abs_out_folder = os.path.abspath(args.out_folder)
    abs_fixed_positions_path = os.path.abspath(args.fixed_filename)
    fixed_positions_filename = os.path.basename(args.fixed_filename)
    
    # Create output directory
    os.makedirs(abs_out_folder, exist_ok=True)
    
    # Build Docker image if requested
    if args.build_image:
        print("Building Docker image...")
        try:
            subprocess.run(["docker", "build", "-t", "proteinmpnnab", "."], cwd=script_dir, check=True)
        except subprocess.CalledProcessError as e:
            print(f"Error building Docker image: {e}", file=sys.stderr)
            sys.exit(1)
    
    # Print run configuration
    print("Running ProteinMPNN with:")
    print(f"  PDB file: {args.pdb_path_in}")
    print(f"  Chains: {args.pdb_path_chains}")
    print(f"  Save probs: {args.save_probs}")
    print(f"  Output folder: {abs_out_folder}")
    print(f"  Fixed positions: {abs_fixed_positions_path}")
    
    # Remove existing container if it exists
    subprocess.run(["docker", "rm", "pmpnn"], stderr=subprocess.DEVNULL, check=False)
    
    # Build docker run command
    weights_dir = os.path.join(os.path.dirname(script_dir), "rfdiff-ab", "weights")
    docker_cmd = [
        "docker", "run",
        "--name", "pmpnn",
        "--gpus", "all",
        "-w", "/opt/rfantibody",
        "-v", f"{weights_dir}:/opt/rfantibody/weights",
        "-v", f"{abs_pdb_path}:/home/proteinmpnn/{pdb_filename}",
        "-v", f"{abs_fixed_positions_path}:/home/proteinmpnn/{fixed_positions_filename}",
        "proteinmpnnab",
        "poetry", "run", "python3", "src/rfantibody/proteinmpnn/model/protein_mpnn_run.py",
        "--path_to_model_weights", "/opt/rfantibody/weights/",
        "--pdb_path", f"/home/proteinmpnn/{pdb_filename}",
        "--pdb_path_chains", args.pdb_path_chains,
        "--fixed_positions_jsonl", f"/home/proteinmpnn/{fixed_positions_filename}",
        "--out_folder", "/home/proteinmpnn/outputs"
    ]
    
    # Add save_probs flag if requested
    if args.save_probs:
        docker_cmd.extend(["--save_probs", "1"])
    
    # Run Docker container
    try:
        subprocess.run(docker_cmd, check=True)
    except subprocess.CalledProcessError as e:
        print(f"Error running Docker container: {e}", file=sys.stderr)
        subprocess.run(["docker", "rm", "pmpnn"], stderr=subprocess.DEVNULL, check=False)
        sys.exit(1)
    
    # Copy outputs from container
    try:
        subprocess.run(
            ["docker", "cp", "pmpnn:/home/proteinmpnn/outputs/seqs", abs_out_folder],
            check=True
        )
        subprocess.run(
            ["docker", "cp", "pmpnn:/home/proteinmpnn/outputs/probs", abs_out_folder],
            check=True
        )
    except subprocess.CalledProcessError as e:
        print(f"Error copying outputs: {e}", file=sys.stderr)
    
    # Clean up container
    subprocess.run(["docker", "rm", "pmpnn"], stderr=subprocess.DEVNULL, check=False)
    
    print(f"Results should be available in {abs_out_folder} directory")


if __name__ == "__main__":
    main()
