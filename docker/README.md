# Container images

Every module pins its image by tag; nothing uses `latest`. Images built from this repository are Seqera Containers
(Wave) builds of a conda environment, whose Python packages come from pip in all but the harmonypy, muon, scvi-tools,
pybanksy, openTSNE and scanpy 1.13 ones:

| Image | Built from | Used by |
|---|---|---|
| `community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90` | `scanpy/environment.yml` | log1pnorm, HVG, TF-IDF, CPU residual regression, CPU PCA, CPU LSI, UMAP, figures, inspect, assemble, kNN agreement, report |
| `community.wave.seqera.io/library/python_scanpy_anndata_pandas:68d62fe75d1f2755` | `scanpy-1.13/environment.yml` | PFlog (scanpy ≥ 1.13, Python 3.13) |
| `community.wave.seqera.io/library/python_harmonypy_anndata_pandas:9d58285399213438` | `harmonypy/environment.yml` | CPU Harmony |
| `community.wave.seqera.io/library/python_muon_mudata_mofapy2_pruned:f1639873f9bbbdff` | `muon/environment.yml` | WNN, MOFA+ |
| `community.wave.seqera.io/library/python_pip_gcc_conda-gcc-specs_pruned:b8199b0e3c90fd81` | `snapatac2/environment.yml` | accessible-peak selection, CPU spectral, joint spectral |
| `community.wave.seqera.io/library/python_scvi-tools_pytorch_mudata_pruned:e2eb56eb6c684141` | `scvi-tools/environment.yml` | scVI, scANVI, PeakVI, MultiVI, ResolVI, scVIVA, on CPU and GPU |
| `quay.io/cellgeni/bivi:0.1.1` | `bivi/Dockerfile` | biVI, on CPU and GPU |
| `community.wave.seqera.io/library/python_pybanksy_scanpy_anndata_pandas:9967fc91c60220f2` | `pybanksy/environment.yml` | BANKSY |
| `community.wave.seqera.io/library/python_opentsne_anndata_pandas:a3dcc9435a815632` | `opentsne/environment.yml` | CPU t-SNE |
| `community.wave.seqera.io/library/python_pip_scib-metrics_jaxcuda12_pruned:76f04a4c8c409e92` | `scib-metrics/environment.yml` | scib-metrics on CPU and GPU |
| `quay.io/cellgeni/rapids-singlecell:0.18.1` | cellgeni/nf-metacells `docker/rapids-singlecell` | every GPU path except scib and the scvi-tools models; GPU t-SNE through its cuML |
| `quay.io/cellgeni/adata-cli:0.17.11` | cellgeni/adata-cli | convert, attach metadata, concat, split |

- **The scanpy and snapATAC2 environments** are those of cellgeni/nf-metacells, so the two pipelines share their
  images.
- **The scib-metrics image** gets its CUDA 12 libraries from the `jax[cuda12]` pip wheels. It needs only the host
  driver (Singularity `--nv`, Docker `--gpus all`), and the same image runs on CPU.
- **The scvi-tools image** has conda-forge's PyTorch 2.12 built for CUDA 12.9, which runs on the farm's driver 550
  through CUDA's minor-version compatibility, with kernels from sm_50 to sm_120 (V100s included). The same image
  trains on the CPU. Its Wave build was marked failed (exit 137, in the cache export) although the image had been
  pushed: check the registry before rebuilding.
- **The biVI image** is the scvi-tools image with the bivi package added
  ([cellgeni/biVI](https://github.com/cellgeni/biVI): biVI's code from the paper repository,
  [pachterlab/CGCCP_2023](https://github.com/pachterlab/CGCCP_2023) at commit 8e4b6c9, packaged with the authors'
  agreement). It is not on PyPI, so pip installs it from its git tag, which tags the image, without its dependencies
  (the base image has them, apart from `importlib_resources`). A Docker build on cellgeni's build host, pushed to
  quay.io.
- **The pybanksy image:** pybanksy is on bioconda only (1.3.5, GPL-3.0), not on PyPI, so the environment is conda
  only and builds without a Wave token.
- **The scanpy 1.13 image:** scanpy 1.13 needs Python 3.13, so PFlog's `pp.normalize_shifted_clr` has an image of its
  own (conda only) until `scanpy/environment.yml` moves to 1.13.
- **CUDA 12 only:** the farm's driver is 550 (CUDA 12.4).
- **Pip packages need a signed-in Wave build** (since December 2026: "Missing user access token - pip packages
  require an authenticated user"). The harmonypy, pybanksy and openTSNE environments are conda only, so they build without a token; an image
  with pip packages needs `TOWER_ACCESS_TOKEN` set for `nextflow inspect`.

## Building a Wave image

A Wave tag is a hash of the whole environment file: any edit, even to a comment, gives a new image, whose tag must
then go into the modules' `container` lines.

```bash
cd docker/wave
nextflow inspect main.nf -concretize    # prints the community.wave.seqera.io names, building what is new
```

`docker/wave/nextflow.config` turns on Wave with `freeze = true`, which pushes the build to the public
`community.wave.seqera.io` registry.

## Pulling large images on the farm

The login node's `/tmp` is too small for the scib-metrics and scvi-tools images ("no space left on device"). Pull large images on a
compute node with `SINGULARITY_TMPDIR=$TMPDIR`, then copy them into `/nfs/cellgeni/singularity/images/` under
`sg cellgeni`, named as Nextflow names them (`<registry>-<path with / as ->-<tag>.img`).
