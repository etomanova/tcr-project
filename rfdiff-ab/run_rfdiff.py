#!/usr/bin/env python3
import argparse
import os
import subprocess
import sys
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(
        description="Run RFdiffusion with Docker",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Example:
  %(prog)s -t ./target.pdb -f ./framework.pdb -n 50
        """
    )
    
    # Required arguments
    parser.add_argument(
        "-t", "--target_pdb",
        required=True,
        help="Path to target PDB file"
    )
    parser.add_argument(
        "-f", "--framework_pdb",
        required=True,
        help="Path to framework PDB file"
    )
    
    # Optional arguments
    parser.add_argument(
        "-n", "--num_designs",
        default="1",
        help="Number of designs (default: 5)"
    )
    parser.add_argument(
        "-l", "--design_loops",
        default="[L1:7,L2:7,L3:13]",
        help="Design loops (default: [L1:8-13,L2:7,L3:9-11])"
    )
    parser.add_argument(
        "-s", "--hotspot_res",
        default="[T1061, T1062]",
        help="Hotspot residues (default: [T305, T456])"
    )
    parser.add_argument(
        "-b", "--build_image",
        action="store_true",
        help="Build Docker image before running"
    )
    parser.add_argument(
        "-o", "--output",
        default="./output",
        help="Output directory (default: ./output)"
    )
    
    args = parser.parse_args()
    
    # Check if input PDB files exist
    if not os.path.isfile(args.target_pdb):
        print(f"Error: Target PDB file '{args.target_pdb}' not found", file=sys.stderr)
        sys.exit(1)
    
    if not os.path.isfile(args.framework_pdb):
        print(f"Error: Framework PDB file '{args.framework_pdb}' not found", file=sys.stderr)
        sys.exit(1)
    
    # Get script directory (where the Docker files are located)
    script_dir = os.path.dirname(os.path.abspath(__file__))
    
    # Get absolute paths and filenames
    target_dir = os.path.dirname(os.path.abspath(args.target_pdb))
    target_file = os.path.basename(args.target_pdb)
    framework_dir = os.path.dirname(os.path.abspath(args.framework_pdb))
    framework_file = os.path.basename(args.framework_pdb)
    
    if args.build_image:
        print("Building Docker image...")
        try:
            subprocess.run(["docker", "build", "-t", "rfdiffusionab", "."], cwd=script_dir, check=True)
        except subprocess.CalledProcessError as e:
            print(f"Error building Docker image: {e}", file=sys.stderr)
            sys.exit(1)
    
    # Print run configuration
    print("Running RFdiffusion with:")
    print(f"  Target PDB: {args.target_pdb}")
    print(f"  Framework PDB: {args.framework_pdb}")
    print(f"  Num designs: {args.num_designs}")
    print(f"  Design loops: {args.design_loops}")
    print(f"  Hotspot residues: {args.hotspot_res}")
    print("Mounting:")
    print(f"  {target_dir}:/opt/rfantibody/input_target:ro")
    print(f"  {framework_dir}:/opt/rfantibody/input_framework:ro")
    print(f"Saving files to: {args.output}")
    
    # Create output directory
    os.makedirs(args.output, exist_ok=True)
    
    # Remove existing container if it exists
    subprocess.run(["docker", "rm", "rfdiff"], stderr=subprocess.DEVNULL, check=False)
    
    # Build docker run command
    docker_cmd = [
        "docker", "run",
        "--name", "rfdiff",
        "--gpus", "all",
        "-w", "/opt/rfantibody",
        "-v", f"{script_dir}/run.py:/opt/rfantibody/run.py",
        "-v", f"{script_dir}/weights:/opt/rfantibody/weights",
        "-v", f"{target_dir}:/opt/rfantibody/input_target:ro",
        "-v", f"{framework_dir}:/opt/rfantibody/input_framework:ro",
        "rfdiffusionab",
        "python3", "/opt/rfantibody/run.py",
        "--target_pdb", f"/opt/rfantibody/input_target/{target_file}",
        "--framework_pdb", f"/opt/rfantibody/input_framework/{framework_file}",
        "--num_designs", args.num_designs
    ]
    
    # Note: design_loops and hotspot_res are commented out in the original script
    # Uncomment these lines if needed:
    docker_cmd.extend(["--design_loops", args.design_loops])
    docker_cmd.extend(["--hotspot_res", args.hotspot_res])
    
    # Run Docker container
    try:
        subprocess.run(docker_cmd, check=True)
    except subprocess.CalledProcessError as e:
        print(f"Error running Docker container: {e}", file=sys.stderr)
        subprocess.run(["docker", "rm", "rfdiff"], stderr=subprocess.DEVNULL, check=False)
        sys.exit(1)
    
    # Copy outputs from container
    try:
        subprocess.run(
            ["docker", "cp", "rfdiff:/opt/rfantibody/output", args.output],
            check=True
        )
    except subprocess.CalledProcessError as e:
        print(f"Error copying outputs: {e}", file=sys.stderr)
    
    # Note: Container cleanup is commented out in original script
    # Uncomment if you want to remove the container:
    # subprocess.run(["docker", "rm", "rfdiff"], stderr=subprocess.DEVNULL, check=False)
    
    print(f"Results should be available in {args.output} directory")


if __name__ == "__main__":
    main()

