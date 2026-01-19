#!/bin/bash

# Script to run sequence_recovery.py for all experiments and numbered folders
# Usage: ./run_sequence_recovery.sh

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
METADATA_DIR="${SCRIPT_DIR}/data/stcrdab/metadata"
EXPERIMENTS_DIR="${SCRIPT_DIR}/experiments"
OUTPUT_CSV="sequence_recovery_all_experiments.csv"

# Framework metadata (same for all experiments)
FW_METADATA="${METADATA_DIR}/5euo.json"

# Experiment to donor mapping
declare -A DONOR_MAP
DONOR_MAP["hybrid"]="5men.json"
DONOR_MAP["5euo_hybrid_with_8gon"]="8gon.json"
DONOR_MAP["5euo_with_8f5a"]="8f5a.json"

# List of experiments
EXPERIMENTS=("hybrid") #("5euo_hybrid_with_8gon" "5euo_with_8f5a")

# Numbered folders to process
FOLDERS=("_0_imgt" "_1_imgt" "_2_imgt" "_3_imgt" "_4_imgt" "_5_imgt" "_6_imgt" "_7_imgt" "_8_imgt" "_9_imgt" "_10_imgt" "_11_imgt" "_12_imgt" "_13_imgt" "_14_imgt")

echo "=========================================="
echo "Running sequence recovery analysis for all experiments"
echo "Output CSV: ${OUTPUT_CSV}"
echo "=========================================="
echo ""

for exp in "${EXPERIMENTS[@]}"; do
    donor_file="${DONOR_MAP[$exp]}"
    donor_path="${METADATA_DIR}/${donor_file}"
    
    echo "----------------------------------------"
    echo "Experiment: ${exp}"
    echo "Donor: ${donor_file}"
    echo "----------------------------------------"
    
    for folder in "${FOLDERS[@]}"; do
        probs_file="${EXPERIMENTS_DIR}/${exp}/pmpnn_output/${folder}/probs/${folder}.npz"
        
        # Check if probs file exists
        if [[ ! -f "${probs_file}" ]]; then
            echo "[SKIP] ${exp}/${folder} - probs file not found"
            continue
        fi
        
        sample_name="${exp}_n10_${folder}"
        
        echo ""
        echo "[RUN] ${sample_name}"
        echo "Command: python3 scripts/sequence_recovery.py -d ${donor_path} -f ${FW_METADATA} -p ${probs_file} -n ${sample_name} -s -c ${OUTPUT_CSV}"
        echo ""
        
        python3 "${SCRIPT_DIR}/scripts/sequence_recovery.py" \
            -d "${donor_path}" \
            -f "${FW_METADATA}" \
            -p "${probs_file}" \
            -n "${sample_name}" \
            -s \
            -c "${OUTPUT_CSV}"
        
        echo ""
    done
done

echo "=========================================="
echo "All experiments completed!"
echo "Results saved to: ${OUTPUT_CSV}"
echo "=========================================="
