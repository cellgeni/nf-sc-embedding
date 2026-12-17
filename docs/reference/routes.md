---
title: Routes and steps
parent: Reference
nav_order: 5
---

# Routes and steps
{: .no_toc }

A route is a chain of method-level steps; a run is a route with one set of parameter values on one dataset
([How it works](../how-it-works.md)). The lists here are `routeSteps()` and `stepParams()` in
[`workflows/routes.nf`](https://github.com/cellgeni/nf-sc-embedding/blob/main/workflows/routes.nf).

1. TOC
{:toc}

## Routes

| Route | Steps | Embedding | Explained in |
|---|---|---|---|
| `gex:pca` | `preprocess` → `pca` | `X_<run>`, cells × `pca_n_comps` | [log1p(total)](../normalisation/gex/log1p.md), [PCA](../embedding/gex/factorization/pca.md) |
| `atac:lsi` | `selectfeatures` → `lsi` | `X_<run>`, cells × `lsi_n_comps` | [Feature selection](../embedding/atac/factorization/index.md), [LSI](../embedding/atac/factorization/lsi.md) |
| `atac:spectral` | `selectfeatures` → `spectral` | `X_<run>`, cells × up to `spectral_n_comps` | [Feature selection](../embedding/atac/factorization/index.md), [Spectral (atac)](../embedding/atac/factorization/spectral.md) |

The embedding is stored in each dataset's slim object under `X_<run>` and written to `embeddings/<run>.npy`
([Outputs](outputs.md)). Routes that start with the same step share its task: `atac:lsi` and `atac:spectral` with
the same `select_*` values select features once.

## Steps

| Step | Reads | CPU | GPU | `auto` |
|---|---|---|---|---|
| `preprocess` | `gex_counts_key`, `normalize_target_sum`, `hvg_flavor`, `hvg_n_top_genes`, `hvg_batch_key`, `preprocess_engine` | scanpy | rapids-singlecell | CPU |
| `pca` | `pca_n_comps`, `pca_scale`, `seed`, `pca_engine` | scanpy | rapids-singlecell | CPU |
| `selectfeatures` | `atac_counts_key`, `select_n_features`, `select_filter_lower_quantile`, `select_filter_upper_quantile` | snapATAC2 | none | CPU |
| `lsi` | `atac_counts_key`, `tfidf_scale_factor`, `lsi_n_comps`, `lsi_drop_first`, `seed`, `lsi_engine` | NumPy and SciPy's ARPACK | CuPy | GPU |
| `spectral` | `atac_counts_key`, `spectral_n_comps`, `spectral_distance_metric`, `spectral_sample_size`, `spectral_weighted_by_sd`, `seed`, `spectral_engine` | snapATAC2 | a CuPy port of snapATAC2's cosine algorithm | GPU |

A route reads the parameters of all its steps; those are the keys its runs-sheet entries may set
([Runs sheet](runs-sheet.md#keys)). Engines are parameters too, resolved to `cpu` or `gpu` before tasks are named,
so a CPU run and a GPU run never share a task.

## After every run

These run on every distinct embedding task, not per route, and are shared by the runs that end in the same task.
The kNN graph is computed whatever the flags; the UMAP is drawn from it.

| Step | Reads | CPU | GPU | `auto` |
|---|---|---|---|---|
| `neighbors` | `neighbors_n_neighbors`, `neighbors_engine` | scanpy, with scikit-learn's exact search | rapids-singlecell, exact (`brute`) | GPU |
| `umap` (`--umap`) | the graph, `umap_min_dist`, `seed`, `umap_engine` | scanpy | rapids-singlecell | GPU |
| `plots` (`--umap`) | `plot_color_by`, `plot_dpi`, `label_key`, `batch_key`, `gex_counts_key` (for genes) | scanpy | none | CPU |
| `scib` (`--scib`) | `scib_fraction`, `seed`, `label_key`, `batch_key`, `scib_engine` | scib-metrics (jax) | scib-metrics (jax) | GPU |

## Ids

| Item | Id | Example |
|---|---|---|
| dataset | `<name>.<modality>`; a part of a split dataset `<name>.<value>.<modality>` | `atlas.gex`, `pbmc.D1.gex` |
| run | `<dataset>.<run>` | `atlas.gex.pca_grid-03` |
| task | `<dataset>.<step>`, with `-NN` when the runs give that step several distinct parameter sets | `atlas.gex.preprocess-02` |
| graph or UMAP task | its embedding task, then `.neighbors` or `.umap` | `atlas.gex.pca-02.neighbors` |

A step's parameter set includes those of the steps before it. Its sets are numbered in the order the runs sheet
first gives them, across every run, so a task keeps its number on every dataset. The log lists every run and its
tasks before any work starts.

## scib's baselines

With `--scib`, each modality with a route gets a hidden baseline, scib-metrics' unintegrated reference for PCR
comparison:

| Modality | Baseline | Route |
|---|---|---|
| gex | `pca_baseline` | `gex:pca` with the pipeline's parameters |
| atac | `lsi_baseline` | `atac:lsi` with the pipeline's parameters |

A baseline is computed only for datasets with two or more batches, and is not a run: it has no figures and no row in
the tables. A run with the same parameters shares its tasks. The two names are reserved in both sheets.
