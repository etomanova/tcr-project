#!/bin/bash

AF3_OUTPUT_DIR="experiments/final_predictions"
CSV_FILE="dte_rmsd_results_to_hybrid.csv"

for dir in "$AF3_OUTPUT_DIR"/*8f5a*/; do
    dirname=$(basename "$dir")
    
    af_file="/home/ema/Programming/tcr/experiments/5euo_with_8f5a/5euo_with_8f5a_imgt.pdb"
    backbone_file="${dir}backbone.pdb"
    
    if [[ ! -f "$af_file" ]]; then
        echo "Skipping $dirname: 5euo.pdb not found"
        continue
    fi
    
    # Check if backbone.pdb already exists, otherwise rename from _*_imgt.pdb
    if [[ -f "$backbone_file" ]]; then
        echo "Processing $dirname... (using existing backbone.pdb)"
    else
        imgt_file=$(find "$dir" -maxdepth 1 -name "_*_imgt.pdb" | head -n 1)
        
        if [[ -z "$imgt_file" ]]; then
            echo "Skipping $dirname: No backbone.pdb or _*_imgt.pdb file found"
            continue
        fi
        
        echo "Processing $dirname..."
        mv "$imgt_file" "$backbone_file"
        echo "  Renamed $(basename "$imgt_file") -> backbone.pdb"
    fi
    
    # Run DtP_RMSD and save results to CSV
    python3 scripts/DtE_RMSD.py -d "$backbone_file" -p "$af_file" --pred_chains="L,H" -n "$dirname" -s -c "$CSV_FILE"

done

echo "DONE."
