#!/usr/bin/env python3
"""Extract chain_pair_pae_min values from AF3 results and save to JSON."""

import json
from pathlib import Path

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
    
    results = {}
    
    for folder in base_dir.iterdir():
        if not folder.is_dir():
            continue
        
        # Find the summary confidences file
        json_files = list(folder.glob("*_summary_confidences_0.json"))
        if not json_files:
            continue
        
        json_file = json_files[0]
        
        with open(json_file) as f:
            data = json.load(f)
        
        chain_pair_pae_min = data.get("chain_pair_pae_min")
        if chain_pair_pae_min is None:
            print(f"Warning: No chain_pair_pae_min in {json_file}")
            continue
        
        donor = get_donor_pdb(folder.name)
        
        results[folder.name] = {
            "donor": donor,
            "chain_pair_pae_min": chain_pair_pae_min
        }
    
    # Save to JSON
    output_file = base_dir.parent / "chain_pair_pae_min_results.json"
    with open(output_file, "w") as f:
        json.dump(results, f, indent=2)
    
    print(f"Saved {len(results)} entries to {output_file}")

if __name__ == "__main__":
    main()
