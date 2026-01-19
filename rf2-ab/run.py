import argparse
import os
from pathlib import Path
import subprocess
import glob
import re
import pandas as pd
import shutil

parser = argparse.ArgumentParser()
parser.add_argument("--pdb", type=str, required=True, help="Path to the PDB file or directory")
parser.add_argument("--num_recycles", type=str, required=False, help="Number of recycles to perform. (Default: 10)")
# parser.add_argument("--heavy", type=str, help="Heavy chain ID (Only if converting from Chothia)")
# parser.add_argument("--light", type=str, help="Light chain ID (Only if converting from Chothia)")
# parser.add_argument("--target", type=str, help="Target chain ID (Only if converting from Chothia)")
args = parser.parse_args()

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
if args.num_recycles:
    extra_args.extend([f"inference.num_recycles={args.num_recycles}"])

os.makedirs("output", exist_ok=True)
args = [
    'poetry', 'run', 'python', '/opt/rfantibody/scripts/rf2_predict.py',
    f'input.pdb_dir={args.pdb}',
    'output.pdb_dir=output/',
] + extra_args

print("Running with args: ", args)
subprocess.run(args)

scores = []
for pdb in glob.glob('output/*.pdb'):
    new_pdb_name = pdb.replace('_best', '')
    os.rename(pdb, new_pdb_name)

    pattern = r"SCORE\s+([\w_]+):\s*([\d\.]+)"
    matches = re.findall(pattern, open(new_pdb_name).read())

    pdb_scores = {k: round(float(v), 2) for k, v in matches}
    scores.append(pdb_scores)

df = pd.DataFrame(scores)
df.to_csv('output/scores.csv', index=False)