#!/bin/bash
set -e

docker build -t rfdiffusionab .

docker run -it --gpus all \
    -v $(pwd)/run.py:/opt/rfantibody/run.py \
    -v $(pwd)/weights:/opt/rfantibody/weights \
    rfdiffusionab /bin/bash