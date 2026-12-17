---
title: Using the outputs
parent: Guides
nav_order: 7
---

# Using the outputs
{: .no_toc }

Every embedding is published three ways: as a numpy file of its own, in its dataset's slim object, and listed in
`index/embeddings.csv`. Load the one that fits.

1. TOC
{:toc}

## One embedding: the numpy file

`embeddings/<run>.npy` holds one run's embedding (cells × components, float32), and `umap/<run>.npy` its UMAP
(cells × 2). Their rows follow `embeddings/obs_names.txt`, one cell name per line:

```python
import numpy as np
import pandas as pd

folder = "results/gex/atlas"
cells = pd.Index(open(f"{folder}/embeddings/obs_names.txt").read().splitlines())
pca = np.load(f"{folder}/embeddings/pca_grid-01.npy")
umap = np.load(f"{folder}/umap/pca_grid-01.npy")
```

To put it into an AnnData of the same cells, align by name, never by position:

```python
adata.obsm["X_pca_grid-01"] = pd.DataFrame(pca, index=cells).loc[adata.obs_names].to_numpy()
```

## Every embedding: the slim object

`<dataset>.embeddings.h5ad` holds the dataset's obs and every run's embedding (`obsm['X_<run>']`) and UMAP
(`obsm['X_umap_<run>']`), without the counts. It is small, so it opens fast:

```python
import anndata as ad

slim = ad.read_h5ad("results/gex/atlas/atlas.gex.embeddings.h5ad")
list(slim.obsm)          # ['X_pca', 'X_pca_grid-01', ..., 'X_umap_pca', ...]
```

`embeddings/embeddings.csv` lists the entries, with each run's step, components, device and runtime, and
`embeddings.json` the step summaries with every parameter and tool version.

With `--assemble`, the dataset's counts object is also written with every embedding and UMAP in its obsm
(`<dataset>.assembled.h5ad`): the full matrix plus the embeddings, in one file.

## Across datasets: the index

`index/embeddings.csv` has one row per run and dataset, with the paths of its files:

| Column | |
|---|---|
| `id`, `run`, `dataset`, `modality`, `route` | which embedding it is |
| `dir` | the dataset's folder, under `--outdir` |
| `key`, `umap_key` | its obsm keys in the slim object (`umap_key` empty without `--umap`) |
| `embeddings` | the slim object |
| `embedding_npy`, `umap_npy` | the numpy files |
| `adata` | the dataset's counts object |

```python
runs = pd.read_csv("results/index/embeddings.csv")
lsi = runs[(runs.modality == "atac") & (runs.run == "lsi")]
arrays = {r.dataset: np.load(r.embedding_npy) for r in lsi.itertuples()}
```

`index/runs.csv` gives each run's parameters, and `index/datasets.csv` each dataset's samples, cells and batches.

## nf-metacells

[nf-metacells](https://github.com/cellgeni/nf-metacells) builds metacells from embeddings it is given.
`index/embeddings.csv` is the handoff: each row pairs a counts object (`adata`) with an embedding of the same cells
(`embedding_npy`, or `key` in the slim object `embeddings`). nf-metacells' documentation says how to pass it.

## Starting again from the outputs

`index/embeddings.csv` is also an embeddings sheet: give it to `--embeddings` to redraw the figures or add scib
scores without computing the embeddings again ([Starting from embeddings](from-embeddings.md)).
