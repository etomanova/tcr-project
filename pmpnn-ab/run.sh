#!/bin/bash
set -e

# Default values
PDB_PATH_IN=""
PDB_PATH_CHAINS=""
FIX_POSITIONS=""
FIXED_POSITIONS_PATH="fixed_positions.jsonl"
OUT_FOLDER="./outputs"
SAVE_PROBS=""
BUILD_IMAGE=0

PARSED=$(getopt -o "i:c:pfo:n:b" --long "pdb_path_in:,pdb_path_chains:,save_probs,fix_non_loops,out_folder:,fixed_filename:,build_image" -n "$0" -- "$@")

if [ $? -ne 0 ]; then
    echo "Failed to parse arguments" >&2
    exit 1
fi

eval set -- "$PARSED"

while true; do
    case "$1" in
        -i|--pdb_path_in)
            PDB_PATH_IN="$2"
            shift 2
            ;;
        -c|--pdb_path_chains)
            PDB_PATH_CHAINS="$2"
            shift 2
            ;;
        -p|--save_probs)
            SAVE_PROBS="1"
            shift
            ;;
        -f|--fix_non_loops)
            FIX_POSITIONS="1"
            shift
            ;;
        -o|--out_folder)
            OUT_FOLDER="$2"
            shift 2
            ;;
        -n|--fixed_filename)
            FIXED_POSITIONS_PATH="$2"
            shift 2
            ;;
        -b|--build_image)
            BUILD_IMAGE=1
            shift
            ;;
        --)
            shift
            break
            ;;
        *)
            echo "Programming error" >&2
            exit 1
            ;;
    esac
done

# Check required arguments
if [[ -z "$PDB_PATH_IN" || -z "$PDB_PATH_CHAINS" ]]; then
    echo "Usage: $0 -i <pdb_path_in> -c <pdb_path_chains> [-p]"
    echo ""
    echo "Required:"
    echo "  -i, --pdb_path_in       Path to input PDB file"
    echo "  -c, --pdb_path_chains   Chain identifier (e.g., 'L')"
    echo ""
    echo "Optional:"
    echo "  -p, --save_probs        Save probabilities (flag): will save npz file"
    echo "  -f, --fix_non_loops     Fix non-loops (flag): Only loops will be designed (4+ consecutive Gs)"
    echo "  -n, --fixed_filename    Path to JSONL file with fixed positions"
    echo ""
    echo "Example:"
    echo "  $0 -i output/tcr/rfdiffusion/0.pdb -c L -p"
    exit 1
fi

# Check if file exists
if [[ ! -f "$PDB_PATH_IN" ]]; then
    echo "Error: PDB file '$PDB_PATH_IN' not found" >&2
    exit 1
fi

if [[ -n "$FIX_POSITIONS" ]]; then
    echo "Extracting fixed positions from $PDB_PATH_IN, saving to $FIXED_POSITIONS_PATH"
    echo $(which python3)
    echo $(whoami)
    python3 extract_fixed_positions.py --pdb_path "$PDB_PATH_IN" --chains "$PDB_PATH_CHAINS" --output "$FIXED_POSITIONS_PATH"
fi

# Get absolute paths
ABS_PDB_PATH=$(realpath "$PDB_PATH_IN")
PDB_FILENAME=$(basename "$PDB_PATH_IN")
ABS_OUT_FOLDER=$(realpath "$OUT_FOLDER")
ABS_FIXED_POSITIONS_PATH=$(realpath "$FIXED_POSITIONS_PATH")
FIXED_POSITIONS_FILENAME=$(basename "$FIXED_POSITIONS_PATH")
# Create output directory
mkdir -p "$ABS_OUT_FOLDER"

echo "Building Docker image..."
if [[ "$BUILD_IMAGE" -eq 1 ]]; then
    docker build -t proteinmpnnab .
fi

echo "Running ProteinMPNN with:"
echo "  PDB file: $PDB_PATH_IN"
echo "  Chains: $PDB_PATH_CHAINS"
echo "  Save probs: $SAVE_PROBS"
echo "  Output folder: $ABS_OUT_FOLDER"
echo "  Fixed positions: $ABS_FIXED_POSITIONS_PATH"

docker rm pmpnn 2>/dev/null || true
docker run --name pmpnn --gpus all \
    -w /opt/rfantibody \
    -v $(pwd)/../rfdiff-ab/weights:/opt/rfantibody/weights \
    -v "$ABS_PDB_PATH":/home/proteinmpnn/"$PDB_FILENAME" \
    -v "$ABS_FIXED_POSITIONS_PATH":/home/proteinmpnn/"$FIXED_POSITIONS_FILENAME" \
    proteinmpnnab poetry run python3 src/rfantibody/proteinmpnn/model/protein_mpnn_run.py \
    --path_to_model_weights /opt/rfantibody/weights/ \
    --pdb_path /home/proteinmpnn/"$PDB_FILENAME" \
    --pdb_path_chains "$PDB_PATH_CHAINS" \
    --fixed_positions_jsonl /home/proteinmpnn/"$FIXED_POSITIONS_FILENAME" \
    --out_folder /home/proteinmpnn/outputs$([[ -n "$SAVE_PROBS" ]] && echo " --save_probs 1")


docker cp pmpnn:/home/proteinmpnn/outputs/seqs "$ABS_OUT_FOLDER"
docker cp pmpnn:/home/proteinmpnn/outputs/probs "$ABS_OUT_FOLDER"

docker rm pmpnn 2>/dev/null || true

echo "Results should be available in $ABS_OUT_FOLDER directory"