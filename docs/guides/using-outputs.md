---
title: Using the outputs
parent: Guides
nav_order: 7
---

# Using the outputs
{: .no_toc }

Every embedding is published three ways: as a numpy file of its own, in its dataset's slim object, and listed in
`index/embeddings.csv`. Load the one that fits. Its kNN graph is published next to it, for clustering, and the
normalised matrix it read in `processed/tasks/`.

1. TOC
{:toc}

## One embedding: the numpy file

`embeddings/runs/<run>.npy` holds one run's embedding (cells × components, float32), and `lowdim/umap/<run>.npy` and
`lowdim/tsne/<run>.npy` its UMAP and t-SNE (cells × 2). Their rows follow the folder's `obs_names.txt`, one cell name
per line:

```python
import numpy as np
import pandas as pd

folder = "results/atlas/gex"
cells = pd.Index(open(f"{folder}/obs_names.txt").read().splitlines())
pca = np.load(f"{folder}/embeddings/runs/pca_grid-01.npy")
umap = np.load(f"{folder}/lowdim/umap/pca_grid-01.npy")
tsne = np.load(f"{folder}/lowdim/tsne/pca_grid-01.npy")
```

To put it into an AnnData of the same cells, align by name, never by position:

```python
adata.obsm["X_pca_grid-01"] = pd.DataFrame(pca, index=cells).loc[adata.obs_names].to_numpy()
```

## Every embedding: the slim object

`<dataset>.embeddings.h5ad` holds the dataset's obs and every run's embedding (`obsm['X_<run>']`), UMAP
(`obsm['X_umap_<run>']`) and t-SNE (`obsm['X_tsne_<run>']`), without the counts. It is small, so it opens fast:

```python
import anndata as ad

slim = ad.read_h5ad("results/atlas/gex/atlas.gex.embeddings.h5ad")
list(slim.obsm)          # ['X_pca', 'X_pca_grid-01', ..., 'X_umap_pca', ..., 'X_tsne_pca', ...]
```

`embeddings/embeddings.csv` lists the embeddings, with each run's route, task, parameters, components, device and
runtime, and `embeddings.json` every step's summary with its tool versions. `neighbors/` lists the graphs in the same
way, and `lowdim/` the UMAPs and t-SNEs (`umap.csv`, `tsne.csv`) ([Outputs](../reference/outputs.md#the-slim-object-and-the-listings)).

With `--assemble`, the dataset's counts object is also written with every embedding, UMAP and t-SNE in its obsm
(`<dataset>.assembled.h5ad`): the full matrix plus the embeddings, in one file.

## A multiome dataset's shared cells

A shared folder ([Outputs](../reference/outputs.md#a-shared-folder)) has no slim object: each of its two objects
holds its counts and its modality's embeddings, UMAPs and t-SNEs, with the same cells in the same order. The numpy files,
listings and graphs are as in any folder, for the runs of both modalities:

```python
import anndata as ad
import pandas as pd

rna = ad.read_h5ad("results/atlas/atlas.shared.gex.h5ad")    # obsm X_pca, ..., X_umap_pca, ..., X_tsne_pca, ...
atac = ad.read_h5ad("results/atlas/atlas.shared.atac.h5ad")  # obsm X_lsi, X_spectral, ...
assert (rna.obs_names == atac.obs_names).all()
rna.obsm["X_lsi"] = atac.obsm["X_lsi"]                       # both modalities' embeddings on one object

listing = pd.read_csv("results/atlas/embeddings/embeddings.csv")
listing.route.str.split(":").str[0].value_counts()            # gex 5, atac 2
```

## The matrix an embedding read

`processed/tasks/<task>.h5ad` is the matrix an embedding read: the output of its normalisation and selection, `X` only
(float32 CSR), with the cell names and the selection's statistics in `var`. The `processed` column of
`embeddings/embeddings.csv` names each run's file, and is empty for a run that read the counts object:

```python
import anndata as ad

listing = pd.read_csv("results/atlas/gex/embeddings/embeddings.csv")
task = listing.set_index("name").loc["pca_grid-01", "processed"]      # e.g. hvg-02
hvg = ad.read_h5ad(f"results/atlas/gex/processed/tasks/{task}.h5ad")      # cells x selected genes, log-normalised
```

Its cells are the counts object's, in the same order, so the selected genes' expression can go back on it:
`adata.var["selected"] = adata.var_names.isin(hvg.var_names)`. `processed/processed.csv` lists the dataset's
matrices with their steps and parameters, and `index/processed.csv` those of every dataset
([Outputs](../reference/outputs.md#processed-matrices)).

## Picking a run by its parameters

In a grid, runs are named `<entry>_grid-NN`; the listing says what each one is. Runs with the same `task` share an
embedding, so keep one of each:

```python
listing = pd.read_csv("results/atlas/gex/embeddings/embeddings.csv")
listing[listing.hvg_n_top_genes == 2000][["name", "task", "pca_n_comps"]]
distinct = listing.drop_duplicates("task")
```

Parameter values are read as pandas infers them; an empty cell (a parameter the run's steps do not read) is NaN.
`normalize`, `select` and `select_on` are columns too: `listing[listing.select_on == "counts"]`.

## Clustering: the kNN graphs

Every run's kNN graph is in `neighbors/`, as two scipy sparse matrices with rows and columns in `obs_names.txt`'s
order: `connectivities/<run>.npz`, which clustering reads, and `distances/<run>.npz`.
Leiden on the counts object, whose cells are in that order:

```python
import scanpy as sc
import scipy.sparse as sp

adata = sc.read_h5ad("results/atlas/gex/atlas.gex.h5ad")
sc.tl.leiden(adata, adjacency=sp.load_npz("results/atlas/gex/neighbors/connectivities/pca_grid-01.npz"),
             key_added="leiden_pca_grid-01")
```

For another AnnData of the same cells, reorder the graph by name first:

```python
graph = sp.load_npz("results/atlas/gex/neighbors/connectivities/pca_grid-01.npz")
order = cells.get_indexer(adata.obs_names)
graph = graph[order][:, order]
```

## Across datasets: the index

`index/embeddings.csv` has one row per run and dataset, with the paths of its files:

| Column | |
|---|---|
| `id`, `run`, `dataset`, `modality`, `route` | which embedding it is |
| `dir` | the dataset's folder, under `--outdir` (`atlas` for `atlas.shared.gex` and `atlas.shared.atac`) |
| `key`, `umap_key`, `tsne_key` | its obsm keys in the slim object (`umap_key` or `tsne_key` empty when `--lowdim` leaves the method out) |
| `embeddings` | the slim object |
| `embedding_npy`, `umap_npy`, `tsne_npy` | the numpy files |
| `connectivities_npz`, `distances_npz` | the kNN graph |
| `adata` | the dataset's counts object (for shared cells, the object that also holds the embeddings, as `embeddings` does) |
| `params` | the run's parameters, `key=value` pairs joined by `;` (`hvg_n_top_genes=5000;pca_n_comps=50;...`) |

```python
runs = pd.read_csv("results/index/embeddings.csv")
lsi = runs[(runs.modality == "atac") & (runs.run == "lsi")]
arrays = {r.dataset: np.load(r.embedding_npy) for r in lsi.itertuples()}
```

`runs.csv`, at the top of `--outdir`, gives each run's parameters, and `index/datasets.csv` each dataset's samples,
cells and batches.

## nf-metacells

[nf-metacells](https://github.com/cellgeni/nf-metacells) builds metacells from embeddings it is given.
`index/embeddings.csv` is the handoff: each row pairs a counts object (`adata`) with an embedding of the same cells
(`embedding_npy`, or `key` in the slim object `embeddings`). nf-metacells' documentation says how to pass it.

## Starting again from the outputs

`index/embeddings.csv` is also an embeddings sheet: give it to `--embeddings` to redraw the figures or add scib
scores without computing the embeddings again ([Starting from embeddings](from-embeddings.md)).
