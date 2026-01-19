#!/bin/bash

AF3_OUTPUT_DIR="experiments/final_predictions_hybrid"

for dir in "$AF3_OUTPUT_DIR"/*/; do
    dirname=$(basename "$dir")
    
    cif_file="${dir}fold_${dirname}_model_0.cif"
    pdb_file="${dir}fold_${dirname}_model_0.pdb"
    renumbered_file="${dir}af_renumbered.pdb"
    
    if [[ ! -f "$cif_file" ]]; then
        echo "Skipping $dirname: CIF file not found ($cif_file)"
        continue
    fi
    
    echo "Processing $dirname..."
    
    # Convert CIF to PDB
    python3 scripts/mmcif_to_pdb.py -i "$cif_file" -o "$pdb_file"
    
    # Renumber with ImmunoPDB
    python3 scripts/ImmunoPDB.py -i "$pdb_file" -r tr -s imgt -o "$renumbered_file"
    
    echo "Done: $renumbered_file"
done

echo "DONE."
