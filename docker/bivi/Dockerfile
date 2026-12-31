# quay.io/cellgeni/bivi:0.1.1: the bivi package 0.1.1 (cellgeni/biVI: biVI's code from pachterlab/CGCCP_2023 at commit
# 8e4b6c9, unchanged, packaged with the authors' agreement; BSD-2-Clause) on the pipeline's scvi-tools image, so it
# trains with the same scvi-tools (1.5.3), PyTorch (2.12, CUDA 12.9) and anndata as the other generative models, on CPU
# and GPU (see docker/README.md). The package is not on PyPI: pip installs it from its git tag, without dependencies,
# which the base image has, apart from importlib_resources.
ARG BASE=community.wave.seqera.io/library/python_scvi-tools_pytorch_mudata_pruned:e2eb56eb6c684141

FROM python:3.12.16-slim-bookworm AS build
RUN apt-get update && apt-get install -y --no-install-recommends git \
    && rm -rf /var/lib/apt/lists/*
RUN pip install --no-cache-dir --no-deps --target /site \
    "bivi @ git+https://github.com/cellgeni/biVI@0.1.1" \
    importlib_resources==6.5.2

FROM ${BASE}
LABEL org.opencontainers.image.source="https://github.com/cellgeni/nf-sc-embedding" \
      org.opencontainers.image.description="biVI 0.1.1 (the bivi package, cellgeni/biVI) with scvi-tools 1.5.3 for nf-sc-embedding"
COPY --from=build /site /opt/conda/lib/python3.12/site-packages/
COPY Dockerfile /docker/
