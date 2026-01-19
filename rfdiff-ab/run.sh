#!/bin/bash
set -e

# Default values
TARGET_PDB=""
FRAMEWORK_PDB=""
NUM_DESIGNS="5"
DESIGN_LOOPS="[L1:8-13,L2:7,L3:9-11]"
HOTSPOT_RES="[T305, T456]"
OUTPUT="./output"

PARSED=$(getopt -o "t:f:n:l:h:o:" --long "target_pdb:,framework_pdb:,num_designs:,design_loops:,hotspot_res:,output:" -n "$0" -- "$@")

if [ $? -ne 0 ]; then
    echo "Failed to parse arguments" >&2
    exit 1
fi

eval set -- "$PARSED"

while true; do
    case "$1" in
        -t|--target_pdb)
            TARGET_PDB="$2"
            shift 2
            ;;
        -f|--framework_pdb)
            FRAMEWORK_PDB="$2"
            shift 2
            ;;
        -n|--num_designs)
            NUM_DESIGNS="$2"
            shift 2
            ;;
        -l|--design_loops)
            DESIGN_LOOPS="$2"
            shift 2
            ;;
        -h|--hotspot_res)
            HOTSPOT_RES="$2"
            shift 2
            ;;
        -o|--output)
            OUTPUT="$2"
            shift 2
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
if [[ -z "$TARGET_PDB" || -z "$FRAMEWORK_PDB" ]]; then
    echo "Usage: $0 -t <target_pdb> -f <framework_pdb> [options]"
    echo ""
    echo "Required:"
    echo "  -t, --target_pdb       Path to target PDB file"
    echo "  -f, --framework_pdb    Path to framework PDB file"
    echo ""
    echo "Optional:"
    echo "  -n, --num_designs      Number of designs (default: 20)"
    echo "  -l, --design_loops     Design loops (default: [L1:8-13,L2:7,L3:9-11,H1:7,H2:6,H3:5-13])"
    echo "  -h, --hotspot_res      Hotspot residues (default: [T305, T456])"
    echo ""
    echo "Example:"
    echo "  $0 -t ./target.pdb -f ./framework.pdb -n 50"
    exit 1
fi

# Check if files exist
if [[ ! -f "$TARGET_PDB" ]]; then
    echo "Error: Target PDB file '$TARGET_PDB' not found" >&2
    exit 1
fi

if [[ ! -f "$FRAMEWORK_PDB" ]]; then
    echo "Error: Framework PDB file '$FRAMEWORK_PDB' not found" >&2
    exit 1
fi

# Get absolute paths and create input directory structure
TARGET_DIR=$(dirname "$(realpath "$TARGET_PDB")")
TARGET_FILE=$(basename "$TARGET_PDB")
FRAMEWORK_DIR=$(dirname "$(realpath "$FRAMEWORK_PDB")")
FRAMEWORK_FILE=$(basename "$FRAMEWORK_PDB")

echo "Building Docker image..."
# docker build -t rfdiffusionab .

echo "Running RFdiffusion with:"
echo "  Target PDB: $TARGET_PDB"
echo "  Framework PDB: $FRAMEWORK_PDB"
echo "  Num designs: $NUM_DESIGNS"
echo "  Design loops: $DESIGN_LOOPS"
echo "  Hotspot residues: $HOTSPOT_RES"
echo "Mounting:"
echo "  $TARGET_DIR:/opt/rfantibody/input_target:ro"
echo "  $FRAMEWORK_DIR:/opt/rfantibody/input_framework:ro"
echo "Saving files to: $OUTPUT"

# # Create output directory
mkdir -p $OUTPUT

docker run --name rfdiff --gpus all -w /opt/rfantibody \
    -v $(pwd)/run.py:/opt/rfantibody/run.py \
    -v $(pwd)/weights:/opt/rfantibody/weights \
    -v "$TARGET_DIR":/opt/rfantibody/input_target:ro \
    -v "$FRAMEWORK_DIR":/opt/rfantibody/input_framework:ro \
    rfdiffusionab python3 /opt/rfantibody/run.py \
    --target_pdb "/opt/rfantibody/input_target/$TARGET_FILE" \
    --framework_pdb "/opt/rfantibody/input_framework/$FRAMEWORK_FILE" \
    --num_designs "$NUM_DESIGNS" \
    --design_loops "$DESIGN_LOOPS" \
    --hotspot_res "$HOTSPOT_RES"
# docker run --name rfdiff --gpus all \
#     -v $(pwd)/run.py:/opt/rfantibody/run.py \
#     -v $(pwd)/weights:/opt/rfantibody/weights \
#     -v "$TARGET_DIR":/opt/rfantibody/input_target:ro \
#     rfdiffusionab \
#     echo $TARGET_FILE &&

# docker run --name rfdiff --gpus all -w /opt/rfantibody \
#     -v $(pwd)/run.py:/opt/rfantibody/run.py \
#     -v $(pwd)/weights:/opt/rfantibody/weights \
#     -v "$TARGET_DIR":/opt/rfantibody/input_target:ro \
#     -v "$FRAMEWORK_DIR":/opt/rfantibody/input_framework:ro \
#     rfdiffusionab ls input_target/ && mkdir -p ./output && pwd && ls && cp /opt/rfantibody/input_target/$TARGET_FILE ./output


docker cp rfdiff:/opt/rfantibody/output $OUTPUT
docker rm rfdiff

echo "Results should be available in $OUTPUT directory"
