#!/bin/bash
set -e

docker build -t proteinmpnnab .

docker run -it --gpus all \
    -v $(pwd)/run.py:/opt/rfantibody/run.py \
    -v $(pwd)/weights:/opt/rfantibody/weights \
    proteinmpnnab /bin/bash