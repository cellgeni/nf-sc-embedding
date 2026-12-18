---
title: Large data
parent: Guides
nav_order: 8
---

# Large data
{: .no_toc }

Hundreds of thousands of cells, or millions of peaks. The figures here come from REQ-85978's pooled skin-organoid ATAC
object: 115,503 cells × 2.3M peaks, 1.35e9 stored values.

1. TOC
{:toc}

## Memory

Every step that loads a count matrix asks for 8 GB plus a number of bytes per stored value, and more on each retry.
The stored values are counted once per dataset without loading the matrix (`nnz` in `<dataset>.inspect.json`), so a
request follows the data, not the file size. LSI of the object above asks for 58 GB; a request by file size would
have asked for 178 GB.
<!-- LSI peaked at 37 GB on it when it computed its own TF-IDF of the counts. Since phase 12 it reads the TF-IDF of the
selected peaks; its CPU peak on this object is not re-measured (the phase 12 example run is a 4.1e8-value subset, on
GPU). -->

To change a step's request, set `memory` for its processes in a config file. A step that runs on both engines has
a process for each ([Routes and steps](../reference/routes.md#processes)):

```groovy
process {
    withName: '.*:ATAC_LSI|.*:CUPY_LSI' {
        memory = { 120.GB * task.attempt }
    }
}
```

## Put the heavy steps on the GPU

| Step | CPU | GPU (L40S) |
|---|---|---|
| LSI | 36–49 min on 8 CPUs | 76 s |
| spectral | 11 min on 1 CPU | 51 s |

scib-metrics was 14–20 times faster on a GPU in tic-4101, whose PCA scores of 1.3M cells never finished on a CPU.

`--engine auto`, the default, already puts LSI, the spectral embedding, the kNN graphs, UMAP and scib on the GPU
([GPU, engines and queues](engines.md)). GPU steps refuse matrices with 2^31 (2.1e9) or more stored values: run
those on CPU.

## kNN graphs

Every graph is an exact search: each cell's distance to every other cell, so its cost grows with the square of the
cell count. On the GPU (the default) REQ-85978's 17,888-cell ATAC object took 11 s; keep large datasets there rather
than on a CPU (`--neighbors_engine cpu`). The pipeline does not offer an approximate search: on PBMC10K, scanpy's default (pynndescent) kept 94%
of the exact neighbours, and rapids-singlecell's approximate methods 38–98%
([cellgeni/rapids-comparison](https://github.com/cellgeni/rapids-comparison)).

## Fewer features

- **ATAC:** LSI and the spectral embedding use the `--accessible_n_features` most accessible features (default
  100,000) after the quantile filters. More features cost time in proportion; fewer lose rare cell types. With the
  selection on the counts (the default), the TF-IDF writes only those features.
- **RNA:** PCA uses the `--hvg_n_top_genes` highly variable genes (default 5,000).

## Score a fraction of the cells

`--scib_fraction 0.2` scores a stratified, seeded fifth of the cells, the same cells for every run. The figures and
embeddings still use every cell.

## Pooling

adata-cli concatenates the samples of a pooled dataset one input at a time, so pooling needs about the memory of the
result, not of every input at once.

## Don't use a randomized SVD for LSI

A randomized SVD (Halko et al.) computed the LSI above in 5 minutes on a CPU, but the ATAC spectrum decays slowly and
its trailing components did not converge: only 16–27% of the cells' 15 nearest neighbours matched ARPACK's, and scib
bio conservation fell from 0.58 to 0.49. The pipeline keeps ARPACK, and the GPU for speed.
