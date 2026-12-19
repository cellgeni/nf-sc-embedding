# Container images

Every module pins its image by tag; nothing uses `latest`. Images built from this repository are Seqera Containers
(Wave) builds of a conda environment, whose Python packages come from pip in all but the harmonypy and muon ones:

| Image | Built from | Used by |
|---|---|---|
| `community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90` | `scanpy/environment.yml` | log1pnorm, HVG, TF-IDF, CPU residual regression, CPU PCA, CPU LSI, UMAP, figures, inspect, assemble, kNN agreement, report |
| `community.wave.seqera.io/library/python_harmonypy_anndata_pandas:9d58285399213438` | `harmonypy/environment.yml` | CPU Harmony |
| `community.wave.seqera.io/library/python_muon_mudata_mofapy2_pruned:f1639873f9bbbdff` | `muon/environment.yml` | WNN, MOFA+ |
| `community.wave.seqera.io/library/python_pip_gcc_conda-gcc-specs_pruned:b8199b0e3c90fd81` | `snapatac2/environment.yml` | accessible-peak selection, CPU spectral, joint spectral |
| `community.wave.seqera.io/library/python_pip_scib-metrics_jaxcuda12_pruned:76f04a4c8c409e92` | `scib-metrics/environment.yml` | scib-metrics on CPU and GPU |
| `quay.io/cellgeni/rapids-singlecell:0.18.1` | cellgeni/nf-metacells `docker/rapids-singlecell` | every GPU path except scib |
| `quay.io/cellgeni/adata-cli:0.17.11` | cellgeni/adata-cli | convert, attach metadata, concat, split |

- **The scanpy and snapATAC2 environments** are those of cellgeni/nf-metacells, so the two pipelines share their
  images.
- **The scib-metrics image** gets its CUDA 12 libraries from the `jax[cuda12]` pip wheels. It needs only the host
  driver (Singularity `--nv`, Docker `--gpus all`), and the same image runs on CPU.
- **CUDA 12 only:** the farm's driver is 550 (CUDA 12.4).
- **Pip packages need a signed-in Wave build** (since December 2026: "Missing user access token - pip packages
  require an authenticated user"). The harmonypy environment is conda only, so it builds without a token; an image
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

The login node's `/tmp` is too small for the scib-metrics image ("no space left on device"). Pull large images on a
compute node with `SINGULARITY_TMPDIR=$TMPDIR`, then copy them into `/nfs/cellgeni/singularity/images/` under
`sg cellgeni`, named as Nextflow names them (`<registry>-<path with / as ->-<tag>.img`).
