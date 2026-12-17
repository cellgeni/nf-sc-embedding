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
  index/
    datasets.csv  runs.csv  embeddings.csv  scib.csv  assembled.csv
  gex/
    atlas/
      atlas.gex.h5ad              the dataset's counts object
      atlas.gex.embeddings.h5ad   every run's embedding and UMAP, without counts
      atlas.gex.inspect.json
      embeddings/embeddings.csv, embeddings.json, obs_names.txt, <run>.npy
      umap/<run>.npy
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
  embeddings/embeddings.csv       one row per obsm entry of the slim object
  embeddings/embeddings.json      the same entries, each with its step's full summary
  embeddings/obs_names.txt        the cell names, one per line: the row order of every .npy file below
  embeddings/<run>.npy            one run's embedding, cells x components (float32)
  umap/<run>.npy                  one run's UMAP, cells x 2 (--umap)
  plots/<run>.<colour>.png        one UMAP per run and colour (--umap)
  plots/compare.<colour>[.<page>].png   every run of the dataset side by side (--umap, two or more runs)
  scib/runs/<run>.csv             the scores of one run (--scib): those of its embedding task, scored once for
                                  every run that shares it, so the run column holds the task id
  scib/atlas.gex.scib.csv         every run's scores, with Bio conservation, Batch correction and Total (--scib)
  scib/atlas.gex.scib.svg         scib-metrics' results table (--scib)
  atlas.gex.assembled.h5ad        the counts object plus every embedding and UMAP (--assemble, off by default)
```

scib scores only datasets with two or more batches, so a single sample has no `scib/`.

## The slim object

`<dataset>.embeddings.h5ad` holds the dataset's `obs` and every embedding of the dataset in `obsm`, with no count
matrix.

| Column of `embeddings/embeddings.csv` | |
|---|---|
| `name` | the run, or `X_umap_<run>` for its UMAP |
| `key` | the obsm key: `X_<run>` or `X_umap_<run>` |
| `step` | the step that made it: `pca`, `lsi`, `spectral` or `umap` |
| `n_dims` | its dimensions |
| `n_missing` | cells of the dataset without a value (NaN); 0 for every route so far |
| `device` | `cpu` or `gpu` |
| `runtime_s` | the step's runtime in seconds |

`embeddings.json` gives the same entries with each step's summary: its parameters, tool versions, and
step-specific counts such as the spectral embedding's `n_isolated` (cells similar to no other cell, which it puts at
the origin).

Load the whole object, or only the runs you need from their numpy files:

```python
import anndata as ad
import numpy as np

emb = ad.read_h5ad("results/gex/atlas/atlas.gex.embeddings.h5ad")
emb.obsm["X_pca_grid-01"]          # cells x components, indexed by emb.obs_names

x = np.load("results/gex/atlas/embeddings/pca_grid-01.npy")
cells = open("results/gex/atlas/embeddings/obs_names.txt").read().split("\n")[:-1]
```

Every `.npy` file of a dataset has one row per cell of its slim object, in `obs_names.txt`'s order (the counts
object's order). A cell without a value is NaN.

Cell names are the dataset's own: barcodes are made unique once, at ingest (`--barcode_delimiter`), so every file
of a dataset, and every dataset holding the same sample, refers to the same names. Match by name, never by row
position.

## Starting from embeddings

A launch from an embeddings sheet (`--embeddings`) writes the same folders, by each row's `dir` (or, without one, the
dataset's name, with each `.` a level and `gex/` or `atac/` first when the sheet has both), with these differences:

- the counts objects are not copied: `index/datasets.csv` and `index/embeddings.csv` name them where the sheet
  points;
- there is no `index/runs.csv`, and `datasets.csv` has no samples;
- `embeddings/embeddings.csv` has no step, device or runtime: the pipeline did not compute the embeddings.

## Index files

`index/` lists the outputs of every dataset. A path column holds the published file's full path; `dir` is the
dataset's folder, relative to `--outdir`.

| File | Columns |
|---|---|
| `datasets.csv` | id, name, modality, samples (`;`-separated), dir, n_obs, n_batches, adata (the counts object), summary (`inspect.json`) |
| `runs.csv` | run, route, datasets (its filter), steps, then one column per parameter |
| `embeddings.csv` | id, run, dataset, modality, route, dir, key, umap_key (empty without `--umap`), embeddings (the slim object), embedding_npy, umap_npy (empty without `--umap`), adata (the counts object) |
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
