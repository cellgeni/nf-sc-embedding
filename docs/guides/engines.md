---
title: GPU, engines and queues
parent: Guides
nav_order: 3
---

# GPU, engines and queues
{: .no_toc }

Every step that has a GPU implementation runs on CPU or GPU, chosen per tool. The result is the same up to
floating-point noise; what changes is the time, and on a shared farm the time a GPU job waits.

1. TOC
{:toc}

## Choosing the engine

`--engine cpu|gpu|auto` (default `auto`) sets every GPU-capable step. A per-tool parameter overrides it, and so does
a runs-sheet entry (`pca_engine: gpu`).

| Step | Parameter | `auto` | CPU | GPU |
|---|---|---|---|---|
| PCA | `--pca_engine` | CPU | scanpy | rapids-singlecell |
| LSI | `--lsi_engine` | GPU | SciPy (ARPACK), numba products | CuPy (cupyx svds) |
| spectral | `--spectral_engine` | GPU | snapATAC2 | CuPy port of snapATAC2's algorithm |
| scVI, scANVI, PeakVI, MultiVI | `--scvi_engine`, `--scanvi_engine`, `--peakvi_engine`, `--multivi_engine` | GPU | scvi-tools (PyTorch) | the same image, on CUDA |
| UMAP | `--umap_engine` | GPU | scanpy | rapids-singlecell |
| t-SNE | `--tsne_engine` | GPU | openTSNE | cuML |
| scib | `--scib_engine` | GPU | jax on CPU | jax on GPU |
| normalisation (`log1pnorm`, `tfidf`), feature selection (`hvg`, `accessible`), figures | none | CPU | scanpy, NumPy, snapATAC2 | |

`auto` puts on the GPU the steps whose gain is large and grows with the data. PCA of a few thousand genes takes
seconds on a CPU, so it stays there. Normalisation and feature selection have no GPU path. The t-SNE's engines
differ more than floating-point noise: cuML's learning rate after the exaggeration phase is not openTSNE's, so their
layouts agree in structure, not in detail ([Figures](figures.md#t-sne)).

Each engine has a process of its own: a GPU PCA runs as `RAPIDSSINGLECELL_PCA`, a CPU one as `SCANPY_PCA`
([Routes and steps](../reference/routes.md#processes) lists them all). scib-metrics and the scvi-tools models are
the exceptions: one image and one process run on both engines. A config that sets a step's resources names
both (`withName: '.*:ATAC_LSI|.*:CUPY_LSI'`).

The engine is part of a step's parameters: a CPU run and a GPU run never share a task, so a runs sheet can compare
them:

```yaml
- route: atac:lsi
  name: lsi_cpu
  lsi_engine: cpu
- route: atac:lsi
  name: lsi_gpu
  lsi_engine: gpu
```

## How the engines compare

Measured on REQ-85978's pooled skin-organoid ATAC object (115,503 cells × 2.3M peaks, 1.35e9 stored values):

| Step | CPU | GPU (NVIDIA L40S) | Same result |
|---|---|---|---|
| LSI, 50 components | 36–49 min on 8 CPUs, 37 GB | 76 s | every component's correlation 1.0 |
| spectral, 500,000 peaks, snapATAC2's IDF weights | 11 min on 1 CPU (snapATAC2), 34 GB | 51 s | eigenvalues to 1e-8, same scib scores |

scib-metrics on a GPU was 14–20 times faster than on a CPU in tic-4101, whose PCA scores of 1.3M cells never
finished on a CPU.

{: .note }
For small data, the GPU queue's wait is longer than the computation: on the Sanger farm a GPU job waits from minutes
to hours. For a few thousand cells, `--engine cpu` is often faster end to end.

## GPU queues on the Sanger farm

`-profile sanger` sends GPU tasks to `--gpu_queue` (default `gpu`) with an LSF `-gpu` request of `--gpu_gmem` MB of
GPU memory (default 40000, 8000 more on each retry). 40 GB keeps RAPIDS jobs off the V100s, which rapids-singlecell
no longer supports.

| Queue | GPUs | Notes |
|---|---|---|
| `gpu` | A100 80 GB, H100 80 GB (and V100) | the farm's own; often thousands of jobs pending |
| `tiger22-inference` | NVIDIA L40S 46 GB | forwards to the tiger22 cluster; needs `--costcode s4690` |
| `cub22-inference` | | forwards to the cub22 cluster; needs `--costcode s4690` |

```bash
nextflow run cellgeni/nf-sc-embedding -profile sanger --gpu_queue tiger22-inference --costcode s4690 ...
```

CPU tasks stay on the farm's own queues. Check the queues before choosing: `bqueues gpu tiger22-inference
cub22-inference`. On 2026-12-08, `gpu` held about 3,600 pending jobs and `tiger22-inference` ran 272 job slots and
started jobs within a minute; `cub22-inference` started none of ours in 1.5 hours.

{: .warning }
Never send GPU tasks to `gpu-basement`.

## Limits of the GPU paths

- **2^31 stored values:** cuSPARSE indexes with 32-bit integers, so GPU steps refuse a matrix with 2^31 or more
  stored values. Run those steps on CPU.
- **jax falls back to the CPU silently** when it cannot use the GPU. The scib module checks the device and fails
  instead of running slowly.
