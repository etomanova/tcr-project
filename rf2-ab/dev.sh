#!/bin/bash
set -e

docker build -t rf2antibody .

docker run -it --gpus all \
    -v $(pwd)/run.py:/opt/rfantibody/run.py \
    -v $(pwd)/weights:/opt/rfantibody/weights \
    -v $(pwd)/examples:/opt/rfantibody/examples \
    rf2antibody /bin/bash