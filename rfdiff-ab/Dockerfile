FROM nvidia/cuda:11.8.0-cudnn8-devel-ubuntu22.04
RUN DEBIAN_FRONTEND=noninteractive apt-get update && \
    DEBIAN_FRONTEND=noninteractive apt-get install -y \
    software-properties-common && \
    DEBIAN_FRONTEND=noninteractive apt-add-repository -y ppa:deadsnakes/ppa && \
    DEBIAN_FRONTEND=noninteractive apt-get update && \
    DEBIAN_FRONTEND=noninteractive apt-get install -y \
    python3.10 \
    python3-pip \
    pipx \
    vim \
    make \
    wget \
    git

RUN git clone https://github.com/LevitateBio/RFAntibody.git /opt/rfantibody/

RUN alias python=python3.10

RUN pip install poetry pandas
RUN mkdir /opt/rfantibody/include/dgl
RUN wget -O /opt/rfantibody/include/dgl/dgl-2.4.0+cu118-cp310-cp310-manylinux1_x86_64.whl https://data.dgl.ai/wheels/torch-2.3/cu118/dgl-2.4.0%2Bcu118-cp310-cp310-manylinux1_x86_64.whl
WORKDIR /opt/rfantibody/include/USalign
RUN make
RUN poetry install

RUN mkdir -p /opt/rfantibody/scripts/config/
RUN cp -r /opt/rfantibody/src/rfantibody/rfdiffusion/config/inference /opt/rfantibody/scripts/config/
RUN mkdir -p /home/src/rfantibody/rf2/config/
COPY rf2_base.yaml /home/src/rfantibody/rf2/config/base.yaml
COPY run.py /opt/rfantibody/
RUN pip install biotite
COPY model_runners.py /opt/rfantibody/src/rfantibody/rfdiffusion/inference/model_runners.py
ENV HYDRA_FULL_ERROR=1
ENTRYPOINT []
