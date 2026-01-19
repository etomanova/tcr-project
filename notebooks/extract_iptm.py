#!/usr/bin/env python3
"""Extract iptm values from AF3 results and compute mean/std per donor."""

import json
import glob
from pathlib import Path
from collections import defaultdict
import numpy as np

def get_donor_pdb(name):
    if name.startswith("5euo_hybrid_with_8gon"):
        return "8gon"
    elif name.startswith("5euo_with_8f5a"):
        return "8f5a"
    elif name.startswith("hybrid"):
        return "5men"
    else:
        return name.split("_")[0]

def main():
    base_dir = Path("/home/ema/Programming/tcr/experiments/final_predictions")
    
    # Collect iptm values per donor
    donor_iptm = defaultdict(list)
    
    for folder in base_dir.iterdir():
        if not folder.is_dir():
            continue
        
        # Find the summary confidences file
        json_files = list(folder.glob("*_summary_confidences_0.json"))
        if not json_files:
            print(f"Warning: No summary confidences file found in {folder.name}")
            continue
        
        json_file = json_files[0]
        
        with open(json_file) as f:
            data = json.load(f)
        
        iptm = data.get("iptm")
        if iptm is None:
            print(f"Warning: No iptm value in {json_file}")
            continue
        
        donor = get_donor_pdb(folder.name)
        donor_iptm[donor].append(iptm)
    
    # Print mean and std per donor
    print("\nIPTM scores by donor:")
    print("-" * 40)
    for donor in sorted(donor_iptm.keys()):
        values = donor_iptm[donor]
        mean = np.mean(values)
        std = np.std(values)
        print(f"{donor}: mean = {mean:.4f}, std = {std:.4f} (n={len(values)})")

if __name__ == "__main__":
    main()
