# quay.io/cellgeni/bivi:8e4b6c9: biVI (pachterlab/CGCCP_2023 at commit 8e4b6c9, BSD-2-Clause) on the pipeline's
# scvi-tools image, so it trains with the same scvi-tools (1.5.3), PyTorch (2.12, CUDA 12.9) and anndata as the other
# generative models, on CPU and GPU (see docker/README.md). biVI is a paper repository, not a package on PyPI: pip
# installs its BIVI/ folder from the commit, without dependencies (setup.py pins scvi-tools 1.2.2, which the base
# image replaces), plus importlib_resources, which nnNB_module.py imports without declaring it.
ARG BASE=community.wave.seqera.io/library/python_scvi-tools_pytorch_mudata_pruned:e2eb56eb6c684141

FROM python:3.12.16-slim-bookworm AS build
RUN apt-get update && apt-get install -y --no-install-recommends git \
    && rm -rf /var/lib/apt/lists/*
RUN pip install --no-cache-dir --no-deps --target /site \
    "BIVI @ git+https://github.com/pachterlab/CGCCP_2023@8e4b6c99e3bda5d664bea51b89302357538e5bd5#subdirectory=BIVI" \
    importlib_resources==6.5.2

FROM ${BASE}
LABEL org.opencontainers.image.source="https://github.com/cellgeni/nf-sc-embedding" \
      org.opencontainers.image.description="biVI (pachterlab/CGCCP_2023 8e4b6c9) with scvi-tools 1.5.3 for nf-sc-embedding"
COPY --from=build /site /opt/conda/lib/python3.12/site-packages/
COPY Dockerfile /docker/
