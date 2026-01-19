# De Novo TCR Generation Pipeline

Pipeline for generating de novo TCR molecules. Adapts [RFantibody](https://github.com/baker-laboratory/RFAntibody) using RFdiffusion and ProteinMPNN.

## Prerequisites

### ANARCI
Clone and install [ANARCI](https://github.com/oxpig/ANARCI) following their instructions.

### Model Weights
```bash
cd rfdiff-ab && ./download_weights.sh
```
Downloads RFdiffusion, ProteinMPNN, and RF2 weights from IPD.

### Environment
Create the conda environment using the provided `environment.yaml`:

```bash
conda env create -f environment.yaml
conda activate tcr
```

This will install all required dependencies for the pipeline.


## Docker Setup
You need to have [Docker](https://docs.docker.com/get-docker/) installed to use the pipeline with Docker.

Build images for each component:
```bash
cd rfdiff-ab && ./dev.sh
cd pmpnn-ab && ./dev.sh
```

## Usage

### RFdiffusion (backbone generation)
```bash
cd rfdiff-ab
./run.sh -t ./target.pdb -f ./framework.pdb -n 5 \
    -l "[L1:8-13,L2:7,L3:9-11]" \
    -h "[T305,T456]" \
    -o ./output
```

### ProteinMPNN (sequence design)
```bash
cd pmpnn-ab
./run.sh -i ./backbone.pdb -c L -p -f -o ./outputs
```
- `-p`: save probability distributions
- `-f`: fix non-loop positions (only design 4+ consecutive Gs)

### Full Pipeline
See notebooks in root directory:
- `pipeline_8gon.ipynb`
- `pipeline_8f5a.ipynb`
- `pipeline_5men.ipynb`

## Repository Structure

```
experiments/       # Pipeline outputs (starting files, backbones, final designs)
notebooks/         # Analysis notebooks (structural metrics, sequences)
scripts/           # Utilities (metrics, renumbering, hotspots, visualization, batch runs)
data/              # metadata for STCRDab
rfdiff-ab/         # RFdiffusion wrapper
pmpnn-ab/          # ProteinMPNN wrapper
```
