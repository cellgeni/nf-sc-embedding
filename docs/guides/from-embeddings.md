---
title: Starting from embeddings
parent: Guides
nav_order: 6
---

# Starting from embeddings
{: .no_toc }

`--embeddings sheet.csv`, in place of `--input` and `--runs`, starts from embeddings that already exist, from an
earlier run or computed elsewhere (scVI, Harmony, a notebook), and makes the UMAPs, figures, scib scores, slim
objects and numpy files as a full run does.

1. TOC
{:toc}

## Running it

```bash
nextflow run cellgeni/nf-sc-embedding -profile sanger \
    --embeddings embeddings.csv --scib --batch_key sample --outdir results-scib
```

`--embeddings` takes neither `--input` nor `--runs`: giving both, or neither, stops the run at launch.

## The sheet

One row per embedding ([Embeddings sheet](../reference/embeddings-sheet.md) has every column):

```
dataset,modality,run,key,embeddings,adata
atlas.gex,gex,scvi,X_scVI,/lustre/.../atlas_scvi.h5ad,/lustre/.../atlas.h5ad
atlas.gex,gex,harmony,X_pca_harmony,/lustre/.../atlas.h5ad,/lustre/.../atlas.h5ad
atlas.atac,atac,peakvi,X_peakvi,/lustre/.../atlas_atac.h5ad,/lustre/.../atlas_atac.h5ad
```

- **`dataset`** is `<name>.<modality>`; its rows share one counts object (`adata`) and get one output folder. A
  previous run's shared cells are `<name>.shared.gex` and `<name>.shared.atac`, which share their folder.
- **`key`** is the obsm entry in the file `embeddings` (`.h5ad` or `.zarr`): only the cell names and that entry are
  read, so a large object costs little.
- **`adata`** holds the counts and the obs columns `--batch_key` and `--label_key` name.

- **`params`** (optional) gives the run's parameters, `key=value` pairs joined by `;` (`n_latent=10`), which the
  listings show as parameter columns.

A previous run's `index/embeddings.csv` is such a sheet as it is, its route, folder and parameters included: its
other columns are ignored. That redraws the figures with other colours, or adds scib scores to a run made without
`--scib`:

```bash
nextflow run cellgeni/nf-sc-embedding -profile sanger \
    --embeddings results/index/embeddings.csv --scib --plot_color_by 'celltype,sample' --outdir results-scib
```

## What it checks

Before any task runs, every problem of the sheet is listed:

- a dataset is `<name>.<modality>` and has one counts object and one folder;
- its runs have different names, and none is called `pca_baseline` or `lsi_baseline` (scib's baselines);
- two datasets never share a folder, except the two modalities of shared cells, and no folder is called `index`.

Then each dataset's embeddings are read into one slim object, matched to the counts object by cell name, in any
order. An embedding that lacks some of the dataset's cells, or holds cells the counts object lacks, stops the run
with the run's name and the number of cells.

## What it computes

- **UMAPs and t-SNEs** are computed again from the embeddings with `--umap_*` and `--tsne_*`, as `--lowdim` asks;
  any UMAP or t-SNE in the files is ignored.
- **scib's baseline** is computed from each counts object with the pipeline's parameters, as in a full run: give the
  same `--hvg_*` and `--pca_*` (or `--select_*` and `--lsi_*`) as the run being scored, so the baseline matches.
- **Counts objects are not copied:** `index/datasets.csv` and `index/embeddings.csv` name them where they are. A
  shared folder is the exception: it has no slim object, so its two objects are written again, with the counts and
  the embeddings.

The outputs are those of a full run ([Outputs](../reference/outputs.md)): a folder per dataset with the slim object,
`embeddings/runs/<run>.npy`, the kNN graphs in `neighbors/`, `lowdim/umap/<run>.npy` and `lowdim/tsne/<run>.npy`,
figures and scores, and the index
files.
In `embeddings/embeddings.csv`, a row's `route` is the sheet's (default `external`), its `task` its run name, and its
parameters, device and runtime are empty: the pipeline did not compute the embeddings.
