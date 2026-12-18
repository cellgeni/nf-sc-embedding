---
title: Outputs
parent: Reference
nav_order: 6
---

# Outputs
{: .no_toc }

Everything goes under `--outdir` (default `results`). A dataset is named `<name>.<modality>`, for example
`S1.gex` or `atlas.atac`. A run is named after its runs-sheet entry (or route), with `-NN` for grid points
([Runs sheet](runs-sheet.md#run-names)). [Using the outputs](../guides/using-outputs.md) shows how to load them.

1. TOC
{:toc}

## Folders

Each dataset has a folder, and the folders follow the samplesheet:

- **Modality:** `gex/` and `atac/` come first when the samplesheet has both modalities; with one, there is no
  modality level.
- **Datasets:** each named dataset (the `dataset` column) has a folder of its own. A dataset split by an obs column
  (`split_by`) has one folder per value inside it.
- **Samples:** every sample is a dataset too. Their folders are under `samples/` when the samplesheet names datasets,
  and at the dataset level when it names none.

`samples` and `index` are therefore not allowed as dataset or sample names. For a samplesheet with RNA and ATAC
samples S1 and S2, pooled as `atlas`, and `pbmc` split by donor:

```
results/
  software_versions.yml           every tool's version, by process, and the pipeline's and Nextflow's
  runs.csv                        what each run name stands for (below)
  index/
    datasets.csv  embeddings.csv  processed.csv  scib.csv  assembled.csv
  gex/
    atlas/
      atlas.gex.h5ad              the dataset's counts object
      atlas.gex.embeddings.h5ad   every run's embedding and UMAP, without counts
      atlas.gex.inspect.json
      embeddings/embeddings.csv, embeddings.json, obs_names.txt, <run>.npy
      processed/processed.csv, <task>.h5ad
      neighbors/neighbors.csv, neighbors.json, <run>.connectivities.npz, <run>.distances.npz
      umap/umap.csv, umap.json, <run>.npy
      plots/  scib/
    pbmc/D1/ ...  pbmc/D2/ ...    a split dataset: one folder per value
    samples/S1/ ...  samples/S2/ ...
  atac/
    atlas/ ...  samples/S1/ ...
```

## A dataset's folder

```
gex/atlas/
  atlas.gex.h5ad                  the dataset object: pooled, split, converted, or the input as it is (an input
                                  .zarr store keeps its extension)
  atlas.gex.inspect.json          cells, features, stored values, batch and label counts
  atlas.gex.embeddings.h5ad       the slim object: cell names, obs, and every run's embedding (obsm X_<run>) and
                                  UMAP (obsm X_umap_<run>, with --umap); no count matrix, var or layers
  embeddings/embeddings.csv       one row per run's embedding: its route, task and parameters
  embeddings/embeddings.json      the same entries, each with the summary of every step of its route
  embeddings/obs_names.txt        the cell names, one per line: the row order of every .npy and .npz file below
  embeddings/<run>.npy            one run's embedding, cells x components (float32)
  processed/processed.csv         one row per matrix an embedding read: its name, steps and their parameters
  processed/<task>.h5ad           one such matrix (X only), named after the task that wrote it
  neighbors/neighbors.csv         one row per run's kNN graph: its embedding, task and parameters
  neighbors/neighbors.json        the same entries, each with its step summary
  neighbors/<run>.connectivities.npz   one run's kNN graph, cells x cells (scipy sparse CSR, float32)
  neighbors/<run>.distances.npz        the distances to each cell's neighbours, cells x cells (CSR, float32)
  umap/umap.csv, umap.json        one row per run's UMAP, as for the graphs (--umap)
  umap/<run>.npy                  one run's UMAP, cells x 2 (--umap)
  plots/<colour>[.<page>].png     every run of the dataset side by side (--umap, two or more runs)
  plots/<colour>/<run>.png        one UMAP per run and colour (--umap)
  scib/runs/<run>.csv             the scores of one run (--scib): those of its embedding task, scored once for
                                  every run that shares it, so the run column holds the task id
  scib/atlas.gex.scib.csv         every run's scores, with Bio conservation, Batch correction and Total (--scib)
  scib/atlas.gex.scib.svg         scib-metrics' results table (--scib)
  atlas.gex.assembled.h5ad        the counts object plus every embedding and UMAP (--assemble, off by default)
```

scib scores only datasets with two or more batches, so a single sample has no `scib/`.

## The slim object and the listings

`<dataset>.embeddings.h5ad` holds the dataset's `obs` and every embedding and UMAP of the dataset in `obsm`, with no
count matrix. The kNN graphs are not in it: they are the npz files of `neighbors/`.

Each kind of entry has a listing in its folder, a CSV and a JSON with the same entries. A row names its run, the task
that computed it and the run's parameters, so runs of a grid can be told apart, and runs that share a task (the same
parameters up to that step) share an embedding, a graph and a UMAP.

| Column of `embeddings/embeddings.csv` | |
|---|---|
| `name` | the run |
| `key` | its obsm key in the slim object: `X_<run>` |
| `route` | its route, such as `gex:pca` |
| `task` | the task that computed it, within the dataset (`pca-01`): runs with the same task have the same embedding |
| `processed` | the matrix it read, by the task that wrote it (`hvg-01`, a file in `processed/`); empty when it read the counts object |
| one column per parameter | every parameter a run of the dataset has, with its `normalize`, `select` and `select_on`, sorted as in `runs.csv`; empty where the run's steps do not read it |
| `n_dims` | its dimensions |
| `n_missing` | cells of the dataset without a value (NaN); 0 for every route so far |
| `device` | `cpu` or `gpu`, of the route's last step |
| `runtime_s` | the last step's runtime in seconds |

For REQ-85978's pooled RNA dataset, where `pca_grid-04` asks for the same parameters as `pca`:

```
name,key,route,task,processed,gex_counts_key,hvg_flavor,hvg_n_top_genes,log1pnorm_target_sum,normalize,pca_engine,pca_n_comps,pca_scale,seed,select,select_on,n_dims,n_missing,device,runtime_s
pca,X_pca,gex:pca,pca-01,hvg-01,X,seurat,5000,10000.0,log1pnorm,cpu,50,false,4,hvg,normalized,50,0,cpu,11.6
pca_grid-02,X_pca_grid-02,gex:pca,pca-03,hvg-02,X,seurat,2000,10000.0,log1pnorm,cpu,50,false,4,hvg,normalized,50,0,cpu,6.3
pca_grid-04,X_pca_grid-04,gex:pca,pca-01,hvg-01,X,seurat,5000,10000.0,log1pnorm,cpu,50,false,4,hvg,normalized,50,0,cpu,11.6
```

| Column of `neighbors/neighbors.csv` | |
|---|---|
| `name` | the run |
| `embedding` | the run's embedding, by its obsm key |
| `task` | the graph's task (`pca-01.neighbors`): one per embedding task |
| `neighbors_engine`, `neighbors_n_neighbors` | the graph's parameters |
| `n_missing`, `device`, `runtime_s` | as for the embeddings |

`umap/umap.csv` (with `--umap`) has `name`, `key` (`X_umap_<run>`), `embedding`, `task` (`pca-01.umap`), its
parameters (`seed`, `umap_engine`, `umap_min_dist`), then `n_dims`, `n_missing`, `device` and `runtime_s`.

Each JSON holds `n_obs` and the entries: an entry is its CSV row (parameter values are strings, as in `runs.csv`),
plus `source` and `source_key` (the file and obsm key it was read from) and `steps`, the summaries of the steps
behind it in the run's order: an embedding's selection and normalisation, then the embedding step; a graph's or a
UMAP's own.
A summary gives the step's parameters, tool versions, and step-specific counts such as the spectral embedding's
`n_isolated` (cells similar to no other cell, which it puts at the origin).

Load the whole object, or only the runs you need from their numpy files:

```python
import anndata as ad
import numpy as np

emb = ad.read_h5ad("results/gex/atlas/atlas.gex.embeddings.h5ad")
emb.obsm["X_pca_grid-01"]          # cells x components, indexed by emb.obs_names

x = np.load("results/gex/atlas/embeddings/pca_grid-01.npy")
cells = open("results/gex/atlas/embeddings/obs_names.txt").read().split("\n")[:-1]
```

Every `.npy` and `.npz` file of a dataset has one row per cell of its slim object, in `obs_names.txt`'s order (the
counts object's order); a graph's columns are in that order too. A cell without a value is NaN in a `.npy` file, and
an empty row and column in a graph.

## Processed matrices

`processed/` holds the matrices the embeddings read: the output of the step before each embedding (its
normalisation or its selection), once per task that wrote it, named after that task. For the `test_steps` profile's
RNA dataset:

```
gex/S1/processed/
  processed.csv
  hvg-01.h5ad                     log1pnorm > hvg (seurat): read by pca
  hvg-03.h5ad                     log1pnorm > hvg (seurat_v3): read by pca_v3-02 and pca_norm-01
  log1pnorm-02.h5ad               hvg > log1pnorm (seurat_v3): read by pca_v3-01
```

```
name,steps,gex_counts_key,hvg_flavor,hvg_n_top_genes,log1pnorm_target_sum
hvg-01,log1pnorm>hvg,X,seurat,500,10000.0
hvg-03,log1pnorm>hvg,X,seurat_v3,500,10000.0
log1pnorm-02,hvg>log1pnorm,X,seurat_v3,500,10000.0
```

- **A matrix is `X` only:** float32 CSR, the cell names, `var` with the selection's statistics (`hvg`'s dispersions or
  variances, `accessible`'s counts) and `uns` with the step's parameters. It has no counts, layers or obs: the counts
  object has them, with the same cells in the same order.
- **One file per distinct processing.** Runs that share it share the file: LSI and the spectral embedding at their
  defaults read one TF-IDF. The `processed` column of `embeddings/embeddings.csv` names each run's file.
- **A run that reads the counts object has none**, and an empty `processed` cell: a run without a normalisation whose
  selection runs on the counts, or without either (`pca_norm-02` and `pca_raw` in `test_steps`). A selection on the
  counts writes a feature mask, which is not published.
- **`processed.csv`** has the matrix's name, its steps (`log1pnorm>hvg`), then every parameter of those steps, sorted,
  empty where a matrix's steps do not read it.

```python
import anndata as ad

x = ad.read_h5ad("results/gex/S1/processed/hvg-01.h5ad")   # cells x selected genes, log-normalised
```

## kNN graphs

Each embedding task gets one kNN graph, by exact search (scanpy with scikit-learn's brute force on the CPU,
rapids-singlecell's brute force on the GPU), with `--neighbors_n_neighbors` neighbours (default 15, counting the
cell itself) and Euclidean distances. The UMAPs are drawn from it. `<run>.connectivities.npz` holds UMAP's fuzzy
connectivities, which clustering reads, and `<run>.distances.npz` the distances to each cell's other neighbours.

```python
import scanpy as sc
import scipy.sparse as sp

adata = sc.read_h5ad("results/gex/atlas/atlas.gex.h5ad")   # its cells are in obs_names.txt's order
sc.tl.leiden(adata, adjacency=sp.load_npz("results/gex/atlas/neighbors/pca.connectivities.npz"))
```

Cell names are the dataset's own: barcodes are made unique once, at ingest (`--barcode_delimiter`), so every file
of a dataset, and every dataset holding the same sample, refers to the same names. Match by name, never by row
position.

## Starting from embeddings

A launch from an embeddings sheet (`--embeddings`) writes the same folders, by each row's `dir` (or, without one, the
dataset's name, with each `.` a level and `gex/` or `atac/` first when the sheet has both), with these differences:

- the counts objects are not copied: `index/datasets.csv` and `index/embeddings.csv` name them where the sheet
  points;
- `runs.csv` lists each run name with its route, the datasets whose rows have it (`;`-separated ids) and their
  `params`, and no steps; a name whose rows give different parameters has a row for each;
- there is no `processed/` folder (`index/processed.csv` is empty), and `datasets.csv` has no samples;
- in `embeddings/embeddings.csv`, a row's route is the sheet's (default `external`), its task is its run name, its
  parameters are the sheet's `params`, and its device and runtime cells are empty: the pipeline did not compute the
  embeddings. Their kNN graphs and UMAPs are computed as in a full run.

## Runs

`runs.csv`, at the top of `--outdir`, says what each run name stands for. Every dataset and sample that has a run
shares its row: run, route, datasets (the runs sheet's filter; empty: every dataset of the route's modality), steps
(the chain, `log1pnorm>hvg>pca`), then one column per parameter, empty where the run's steps do not read it. The
scib baselines have no row.

## Index files

`index/` lists the outputs of every dataset. A path column holds the published file's full path; `dir` is the
dataset's folder, relative to `--outdir`.

| File | Columns |
|---|---|
| `datasets.csv` | id, name, modality, samples (`;`-separated), dir, n_obs, n_batches, adata (the counts object), summary (`inspect.json`) |
| `embeddings.csv` | id, run, dataset, modality, route, dir, key, umap_key (empty without `--umap`), embeddings (the slim object), embedding_npy, connectivities_npz, distances_npz, umap_npy (empty without `--umap`), adata (the counts object), params (the run's parameters, `key=value` pairs joined by `;`, sorted: what a launch from this sheet shows) |
| `processed.csv` | id (`<dataset>.<task>`), dataset, dir, task, steps, h5ad (the processed matrix); an empty file when no embedding read one |
| `scib.csv` | id, dataset, dir, table, figure (`--scib`) |
| `assembled.csv` | id, dataset, dir, assembled (`--assemble`) |

A row of `embeddings.csv` is what nf-metacells needs for one run: the counts object (`adata`) and an embedding of the
same cells (`key` in `embeddings`). A pooled dataset's embedding is one object, assumed integrated; it is never split
per sample.

## Versions

`software_versions.yml` is the collated versions file of nf-core pipelines: each process with the tools it ran, then
the pipeline's and Nextflow's versions.

```yaml
SCANPY_PCA:
  scanpy: 1.12.6
Workflow:
  cellgeni/nf-sc-embedding: 26-342
  Nextflow: 26.10.7
```

Nextflow's run reports are not written by default; add `-with-report`, `-with-timeline` or `-with-trace` to the
command line for them.
