import argparse
import os
from pathlib import Path
import subprocess
import glob
import re
import pandas as pd
import shutil

parser = argparse.ArgumentParser()
parser.add_argument("--pdb", required=True, type=str, help="Path to the PDB file or directory") # /opt/rfantibody/scripts/examples/example_inputs/rsv_site3.pdb
parser.add_argument("--num_seqs_per_struct", "-n", type=str, required=False, help="Number of designs to generate. (Default: 20)")
# parser.add_argument("--framework_pdb", required=True, type=str, help="Path to the framework PDB file") # /opt/rfantibody/scripts/examples/example_inputs/hu-4D5-8_Fv.pdb
# parser.add_argument("--num_designs", "-n",type=str, required=False, default=20, help="Number of designs to generate. (Default: 20)")
# parser.add_argument("--design_loops", type=str, required=False, default="[L1:8-13,L2:7,L3:9-11,H1:7,H2:6,H3:5-13]", help="Design loops to use. (Default: L1:8-13,L2:7,L3:9-11,H1:7,H2:6,H3:5-13)")
# parser.add_argument("--hotspot_res", type=str, required=False, default="[T305, T456]", help="Hotspot residues to design. (Default: T305, T456)")
# parser.add_argument("--heavy", type=str, help="Heavy chain ID (Only if converting from Chothia)")
# parser.add_argument("--light", type=str, help="Light chain ID (Only if converting from Chothia)")
# parser.add_argument("--target", type=str, help="Target chain ID (Only if converting from Chothia)")

args = parser.parse_args()
PROTMPNN_CMD = """
poetry run python /opt/rfantibody/scripts/proteinmpnn_interface_design.py \
    -pdbdir /opt/rfantibody/scripts/examples/proteinmpnn/example_inputs \
    -outpdbdir /opt/rfantibody/scripts/examples/proteinmpnn/example_outputs \
    -checkpoint_path /opt/rfantibody/weights/ProteinMPNN_v48_noise_0.2.pt
"""
if os.path.isfile(args.pdb):
    os.makedirs("rf_input_pdbs", exist_ok=True)
    shutil.copy(args.pdb, "rf_input_pdbs/")
    args.pdb = "rf_input_pdbs/"
elif os.path.isdir(args.pdb):
    print(f"Processing all PDB files in {args.pdb}")
else:
    raise ValueError(f"Could not find PDB file or directory: {args.pdb}")

# # If we are converting from Chothia, we need to run the following
# if args.heavy or args.light:
#     hlt_args = []
#     if args.heavy:
#         hlt_args.extend([f"--heavy", args.heavy])
#     if args.light:
#         hlt_args.extend([f"--light", args.light])
#     if args.target:
#         hlt_args.extend([f"--target", args.target])

#     if '--target' not in hlt_args:
#         raise ValueError("Target chain ID is required when converting from Chothia. Please provide a target chain ID using the --target flag.")

#     for pdb_file in glob.glob(os.path.join(args.pdb, "*.pdb")):
#         subprocess.run([f"python3", "/opt/rfantibody/scripts/util/chothia2HLT.py", pdb_file, *hlt_args])
#         os.remove(pdb_file)
#         os.rename(pdb_file.replace(".pdb", "_hlt.pdb"), pdb_file)

extra_args = []
if args.num_seqs_per_struct:
    extra_args.extend(['-seqs_per_struct', args.num_seqs_per_struct])
# #extra_args.extend(["--config-name antibody", "inference.ckpt_override_path=/opt/rfantibody/weights/RFdiffusion_Ab.pt"])
# extra_args.extend([f"inference.num_designs={args.num_designs}"])
# if args.hotspot_res:
#     extra_args.extend([f"ppi.hotspot_res={args.hotspot_res}"])
# if args.design_loops:
#     extra_args.extend([f"antibody.design_loops={args.design_loops}"])

os.makedirs("output", exist_ok=True)
args = [
    'poetry', 'run', 'python', '/opt/rfantibody/scripts/proteinmpnn_interface_design.py',
    "-pdbdir", args.pdb,
    "-outpdbdir", "output/",
    "-checkpoint_path", "/opt/rfantibody/weights/ProteinMPNN_v48_noise_0.2.pt"
] + extra_args

print("Running with args: ", args)
subprocess.run(args)
#subprocess.run(RF_DIFF_CMD, shell=True)
# scores = []
# for pdb in glob.glob('output/*.pdb'):
#     new_pdb_name = pdb.replace('_best', '')
#     os.rename(pdb, new_pdb_name)

#     pattern = r"SCORE\s+([\w_]+):\s*([\d\.]+)"
#     matches = re.findall(pattern, open(new_pdb_name).read())

#     pdb_scores = {k: round(float(v), 2) for k, v in matches}
#     scores.append(pdb_scores)

# df = pd.DataFrame(scores)
# df.to_csv('output/scores.csv', index=False)