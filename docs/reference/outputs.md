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

- **Datasets:** each named dataset (the `dataset` column) has a folder of its own. A dataset split by an obs column
  (`split_by`) has one folder per value inside it.
- **Samples:** every sample is a dataset too. Their folders are under `samples/` when the samplesheet names datasets,
  and at the top when it names none.
- **Multiome datasets** (whose rows give both modalities) have their runs on the cells both modalities share in
  their folder, and their runs on each modality's own cells in `gex/` and `atac/` inside it. `--multiome_mode` says
  which they get: `shared` (the default) the first, `independent` the second, `all` both
  ([Datasets](../guides/datasets.md#multiome-datasets)). A dataset with one modality has its runs in its folder.

`samples`, `index` and `shared` are therefore not allowed as dataset or sample names. For a samplesheet with RNA and
ATAC samples S1 and S2, pooled as `atlas`, and an RNA object `pbmc` split by donor, with `--multiome_mode all`:

```
results/
  software_versions.yml           every tool's version, by process, and the pipeline's and Nextflow's
  runs.csv                        what each run name stands for (below)
  report.html                     every folder's figures and scores on one page (below)
  index/
    datasets.csv  embeddings.csv  processed.csv  models.csv  scib.csv  knn_agreement.csv  assembled.csv
  atlas/                          the runs on the cells both modalities share (below)
    atlas.shared.gex.h5ad         their RNA counts, with the RNA runs' embeddings, UMAPs and t-SNEs
    atlas.shared.atac.h5ad        their ATAC counts, with the ATAC runs' embeddings, UMAPs and t-SNEs
    atlas.shared.gex.inspect.json  atlas.shared.atac.inspect.json  obs_names.txt
    embeddings/  processed/  neighbors/  lowdim/  plots/  scib/
    gex/                          the RNA runs on every RNA cell of atlas
      atlas.gex.h5ad              the dataset's counts object
      atlas.gex.embeddings.h5ad   every run's embedding, UMAP and t-SNE, without counts
      atlas.gex.inspect.json
      obs_names.txt               the cells, in the row order of every .npy and .npz file
      embeddings/embeddings.csv, embeddings.json, runs/<run>.npy
      processed/processed.csv, tasks/<task>.h5ad
      neighbors/neighbors.csv, neighbors.json, connectivities/<run>.npz, distances/<run>.npz
      lowdim/umap.csv, umap.json, tsne.csv, tsne.json, umap/<run>.npy, tsne/<run>.npy
      plots/umap/  plots/tsne/  scib/
    atac/ ...                     the ATAC runs on every ATAC cell of atlas
  pbmc/D1/ ...  pbmc/D2/ ...      a split dataset: one folder per value
  samples/S1/ ...  samples/S2/ ...   each as atlas/
```

Under the default `--multiome_mode shared`, `atlas/` and the samples' folders have no `gex/` or `atac/`; under
`independent`, they have only those.

Two cases make folders that look different:

- **A dataset with both modalities but no sample that has both** (its RNA and ATAC come from different rows) has no
  shared runs: under `all` its folder holds only `gex/` and `atac/`, with a warning at launch, and under `shared` the
  launch stops.
- **A folder without `gex/` or `atac/`** holds one modality: its file names say which (`pbmc.D1.gex.h5ad`), and so
  does `index/datasets.csv`'s `modality` column.

## A dataset's folder

```
atlas/gex/
  atlas.gex.h5ad                  the dataset object: pooled, split, converted, or the input as it is (an input
                                  .zarr store keeps its extension)
  atlas.gex.inspect.json          cells, features, stored values, batches and labels
  atlas.gex.embeddings.h5ad       the slim object: cell names, obs, and every run's embedding (obsm X_<run>), UMAP
                                  (obsm X_umap_<run>) and t-SNE (obsm X_tsne_<run>); no count matrix, var or layers
  obs_names.txt                   the cell names, one per line: the row order of every .npy and .npz file below
  embeddings/embeddings.csv       one row per run's embedding: its route, task and parameters
  embeddings/embeddings.json      the same entries, each with the summary of every step of its route
  embeddings/runs/<run>.npy       one run's embedding, cells x components (float32)
  processed/processed.csv         one row per matrix an embedding read: its name, steps and their parameters
  processed/tasks/<task>.h5ad     one such matrix (X only), named after the task that wrote it
  models/tasks/<task>/            a trained generative model (scVI, scANVI, PeakVI, MultiVI, ResolVI, scVIVA), named
                                  after the task that trained it: model.pt (scvi-tools' save) and history.csv (its
                                  training curves)
  neighbors/neighbors.csv         one row per run's kNN graph: its embedding, task and parameters
  neighbors/neighbors.json        the same entries, each with its step summary
  neighbors/connectivities/<run>.npz   one run's kNN graph, cells x cells (scipy sparse CSR, float32)
  neighbors/distances/<run>.npz        the distances to each cell's neighbours, cells x cells (CSR, float32)
  lowdim/umap.csv, umap.json      one row per run's UMAP, as for the graphs
  lowdim/umap/<run>.npy           one run's UMAP, cells x 2 (float32)
  lowdim/tsne.csv, tsne.json      one row per run's t-SNE
  lowdim/tsne/<run>.npy           one run's t-SNE, cells x 2 (float32)
  plots/umap/<colour>[.<page>].png   every run of the dataset side by side, on its UMAP (two or more runs)
  plots/umap/<colour>/<run>.png      one UMAP per run and colour (cells/ without colours)
  plots/tsne/...                  the same figures on the t-SNEs
  plots/spatial/<colour>.png      the cells at their coordinates, a panel per section (a dataset with
                                  obsm[--spatial_key]; cells.png without colours)
  scib/runs/<run>.csv             the scores of one run (--scib): those of its embedding task, scored once for
                                  every run that shares it, so the run column holds the task id
  scib/atlas.gex.scib.csv         every run's scores, with Bio conservation, Batch correction and Total (--scib)
  scib/atlas.gex.scib.svg         scib-metrics' results table (--scib)
  scib/atlas.gex.knn_agreement.csv  the agreement of each pair of runs' kNN graphs (--scib, two or more runs)
  scib/atlas.gex.knn_agreement.svg  its heatmap
  atlas.gex.assembled.h5ad        the counts object plus every embedding and UMAP (--assemble, off by default)
```

`--lowdim` (default `umap,tsne`) says which of `lowdim/umap/` and `lowdim/tsne/` a folder gets, with their obsm
entries and figures; `--lowdim none` computes neither and draws no figure.

scib scores datasets with two or more batches, and datasets with one batch whose cells have labels (`--label_key`):
those get the bio-conservation metrics only. A single sample without labels has scib's kNN agreement table only, when
it has two or more runs ([Scoring with scib](../guides/scib.md)).

## A shared folder

A multiome dataset's runs on its shared cells, under `--multiome_mode shared` or `all`:

```
atlas/
  atlas.shared.gex.h5ad           the shared cells' RNA counts (X, obs and var, as in atlas.gex.h5ad), with every
                                  RNA run's embedding (obsm X_<run>), UMAP (X_umap_<run>) and t-SNE (X_tsne_<run>)
  atlas.shared.atac.h5ad          the same cells' ATAC counts, with every ATAC run's embedding, UMAP and t-SNE; both objects
                                  also hold the multiome runs' (multiome:wnn, multiome:mofa, multiome:spectral,
                                  multiome:multivi)
  atlas.shared.gex.inspect.json, atlas.shared.atac.inspect.json
  obs_names.txt                   the shared cells, in the row order of every .npy and .npz file
  embeddings/embeddings.csv       one row per run of either modality or of both: its route says which
  embeddings/embeddings.json, runs/<run>.npy
  processed/, models/, neighbors/, lowdim/   as in a dataset's folder, for the runs of both modalities
  plots/umap/<colour>[.<page>].png   every run of either modality side by side (two or more runs)
  plots/umap/<colour>/<run>.png      one UMAP per run and colour
  plots/tsne/...                  the same figures on the t-SNEs
  scib/runs/<run>.csv             as in a dataset's folder (--scib)
  scib/atlas.shared.scib.csv      every run's scores, each against its own modality's baseline (--scib)
  scib/atlas.shared.scib.svg
  scib/atlas.shared.knn_agreement.csv, .svg   the kNN agreement of the runs of both modalities (--scib)
```

- **The shared cells** are the cell names the dataset's RNA and ATAC objects have in common, in the RNA object's
  order. Both objects hold them in that order, `obs_names.txt`'s, and so does every `.npy` and `.npz` file.
- **The two objects are the datasets `atlas.shared.gex` and `atlas.shared.atac`**, and their runs
  `atlas.shared.gex.pca`, `atlas.shared.atac.lsi`. The folder's figures and tables are named `atlas.shared`.
- **Multiome runs** ([Modality integration](../methods/multiome/index.md)) belong to the folder: their ids, and their
  rows in the listings and in `index/embeddings.csv`, name the gex dataset (`atlas.shared.gex.wnn`, modality `gex`),
  and their route (`multiome:wnn`) says they embed both. A `multiome:wnn` run's `neighbors/` files are WNN's graph.
  They are scored with the folder's other runs, against the gex baseline.
- **No slim object:** each object holds its runs' embeddings, UMAPs and t-SNEs next to its counts, so there is no copy of
  the counts and no `.assembled.h5ad` either.
- **Colours** come from the RNA object: its obs columns, and its genes for the ATAC runs' panels too.

## The slim object and the listings

`<dataset>.embeddings.h5ad` holds the dataset's `obs` and every embedding, UMAP and t-SNE of the dataset in `obsm`, with no
count matrix (a shared folder has none: its two objects hold them). The kNN graphs are not in it: they are the npz
files of `neighbors/`.

Each kind of entry has a listing in its folder, a CSV and a JSON with the same entries. A row names its run, the task
that computed it and the run's parameters, so runs of a grid can be told apart, and runs that share a task (the same
parameters up to that step) share an embedding, a graph, a UMAP and a t-SNE.

| Column of `embeddings/embeddings.csv` | |
|---|---|
| `name` | the run |
| `key` | its obsm key in the slim object: `X_<run>` |
| `route` | its route, such as `gex:pca` |
| `task` | the task that computed it, within the dataset (`pca-01`): runs with the same task have the same embedding |
| `processed` | the matrix it read, by the task that wrote it (`hvg-01`, a file in `processed/tasks/`); empty when it read the counts object |
| one column per parameter | every parameter a run of the dataset has, with its `normalize`, `select` and `select_on`, sorted as in `runs.csv`; empty where the run's steps do not read it |
| `n_dims` | its dimensions |
| `n_missing` | cells of the dataset without a value (NaN); 0 for every route so far |
| `device` | `cpu` or `gpu`, of the route's last step |
| `runtime_s` | the last step's runtime in seconds |

For REQ-85978's pooled RNA dataset, where `pca_grid-04` asks for the same parameters as `pca`:

```
name,key,route,task,processed,gex_counts_key,hvg_flavor,hvg_n_top_genes,log1pnorm_target_sum,normalize,pca_engine,pca_n_comps,seed,select,select_on,n_dims,n_missing,device,runtime_s
pca,X_pca,gex:pca,pca-01,hvg-01,X,seurat,5000,10000.0,log1pnorm,cpu,50,4,hvg,normalized,50,0,cpu,11.6
pca_grid-02,X_pca_grid-02,gex:pca,pca-03,hvg-02,X,seurat,2000,10000.0,log1pnorm,cpu,50,4,hvg,normalized,50,0,cpu,6.3
pca_grid-04,X_pca_grid-04,gex:pca,pca-01,hvg-01,X,seurat,5000,10000.0,log1pnorm,cpu,50,4,hvg,normalized,50,0,cpu,11.6
```

| Column of `neighbors/neighbors.csv` | |
|---|---|
| `name` | the run |
| `embedding` | the run's embedding, by its obsm key |
| `task` | the graph's task (`pca-01.neighbors`): one per embedding task |
| `neighbors_engine`, `neighbors_n_neighbors` | the graph's parameters |
| `n_missing`, `device`, `runtime_s` | as for the embeddings |

`lowdim/umap.csv` has `name`, `key` (`X_umap_<run>`), `embedding`, `task` (`pca-01.umap`), its parameters (`seed`,
`umap_engine`, `umap_min_dist`), then `n_dims`, `n_missing`, `device` and `runtime_s`. `lowdim/tsne.csv` has the same
columns for the t-SNEs: `key` `X_tsne_<run>`, `task` `pca-01.tsne`, and the parameters `seed`, `tsne_engine` and
`tsne_perplexity`.

Each JSON holds `n_obs` and the entries: an entry is its CSV row (parameter values are strings, as in `runs.csv`),
plus `source` and `source_key` (the file and obsm key it was read from) and `steps`, the summaries of the steps
behind it in the run's order: an embedding's selection and normalisation, then the embedding step; a graph's, a
UMAP's or a t-SNE's own.
A summary gives the step's parameters, tool versions, and step-specific counts such as the spectral embedding's
`n_isolated` (cells similar to no other cell, which it puts at the origin).

Load the whole object, or only the runs you need from their numpy files:

```python
import anndata as ad
import numpy as np

emb = ad.read_h5ad("results/atlas/gex/atlas.gex.embeddings.h5ad")
emb.obsm["X_pca_grid-01"]          # cells x components, indexed by emb.obs_names

x = np.load("results/atlas/gex/embeddings/runs/pca_grid-01.npy")
cells = open("results/atlas/gex/obs_names.txt").read().split("\n")[:-1]
```

Every `.npy` and `.npz` file of a dataset has one row per cell of its slim object, in `obs_names.txt`'s order (the
counts object's order); a graph's columns are in that order too. A cell without a value is NaN in a `.npy` file, and
an empty row and column in a graph.

## Processed matrices

`processed/tasks/` holds the matrices the embeddings read: the output of the step before each embedding (its
normalisation or its selection), once per task that wrote it, named after that task. For the `test_steps` profile's
sample S1, whose RNA and ATAC share one folder:

```
S1/processed/
  processed.csv
  tasks/hvg-01.h5ad               log1pnorm > hvg (seurat): read by pca
  tasks/hvg-03.h5ad               log1pnorm > hvg (seurat_v3): read by pca_v3-02 and pca_norm-01
  tasks/log1pnorm-02.h5ad         hvg > log1pnorm (seurat_v3): read by pca_v3-01
  tasks/tfidf-01.h5ad             accessible > tfidf: read by lsi
  tasks/accessible-02.h5ad        tfidf > accessible: read by lsi_after
```

```
name,steps,accessible_filter_lower_quantile,accessible_filter_upper_quantile,accessible_n_features,atac_counts_key,gex_counts_key,hvg_flavor,hvg_n_top_genes,log1pnorm_target_sum,tfidf_scale_factor
accessible-02,tfidf>accessible,0.005,0.005,100000,X,,,,,10000.0
tfidf-01,accessible>tfidf,0.005,0.005,100000,X,,,,,10000.0
hvg-01,log1pnorm>hvg,,,,,X,seurat,500,10000.0,
hvg-03,log1pnorm>hvg,,,,,X,seurat_v3,500,10000.0,
log1pnorm-02,hvg>log1pnorm,,,,,X,seurat_v3,500,10000.0,
```

- **A matrix is `X` only:** float32 CSR, the cell names, `var` with the selection's statistics (`hvg`'s dispersions or
  variances, `accessible`'s counts) and `uns` with the step's parameters. It has no counts, layers or obs: the counts
  object has them, with the same cells in the same order.
- **One file per distinct processing.** Runs that share it share the file: LSI and the spectral embedding at their
  defaults read one TF-IDF. The `processed` column of `embeddings/embeddings.csv` names each run's file.
- **A run that reads the counts object has none**, and an empty `processed` cell: a run without a normalisation whose
  selection runs on the counts, or without either (`pca_norm-02`, `pca_raw` and `spectral_raw` in `test_steps`). A
  selection on the counts writes a feature mask, which is not published.
- **`processed.csv`** has the matrix's name, its steps (`log1pnorm>hvg`), then every parameter of those steps, sorted,
  empty where a matrix's steps do not read it.

```python
import anndata as ad

x = ad.read_h5ad("results/S1/processed/tasks/hvg-01.h5ad")   # cells x selected genes, log-normalised
```

## Models

`models/tasks/` holds the generative models the runs trained (`gex:scvi`, `gex:scanvi`, `gex:bivi`, `gex:resolvi`,
`gex:scviva`, `atac:peakvi`, `multiome:multivi`), once per task, named after it: a `gex:scanvi` or `gex:scviva` run has two, its
scVI model and the model that continues it, and a `gex:scvi` run with the same `scvi_*` parameters shares the first. For a folder with an
scVI run and an scANVI run at their defaults:

```
atlas/gex/models/
  tasks/scvi/                     read by both runs
    model.pt                      the model's weights, its parameters and its registry (the obs columns it used)
    history.csv                   the loss per epoch (elbo_train, reconstruction_loss_train, kl_local_train, ...)
  tasks/scanvi/
    model.pt  history.csv
```

- **No data:** scvi-tools saves a model without its AnnData, so loading it needs the counts object of the same
  folder, in the same genes: those of the matrix in `processed/` that the run's `processed` cell names (or every
  gene, for a run with neither a normalisation nor a selection).
- **Loading:** with the image's scvi-tools version (`software_versions.yml`), for example

  ```python
  import anndata as ad
  import scvi

  adata = ad.read_h5ad("results/atlas/gex/atlas.gex.h5ad")
  genes = ad.read_h5ad("results/atlas/gex/processed/tasks/hvg.h5ad", backed="r").var_names
  model = scvi.model.SCVI.load("results/atlas/gex/models/tasks/scvi", adata=adata[:, genes].copy())
  ```

  A MultiVI model loads with a MuData of the shared folder's two objects (`rna` and `atac`).
  ResolVI and scVIVA load the same way (`scvi.external.RESOLVI`, `scvi.external.SCVIVA`), after their own setup:
  ResolVI's spatial neighbours (`setup_anndata`) and scVIVA's niches (`preprocessing_anndata`), within each section.
- **`index/models.csv`** lists every model: id (`<dataset>.<task>`), dataset, dir, task, step (`scvi`, `scanvi`,
  `bivi`, `resolvi`, `scviva`, `peakvi` or `multivi`) and model (the folder).

## kNN graphs

Each embedding task gets one kNN graph, by exact search (scanpy with scikit-learn's brute force on the CPU,
rapids-singlecell's brute force on the GPU), with `--neighbors_n_neighbors` neighbours (default 15, counting the
cell itself) and Euclidean distances. The UMAPs are drawn from it. `neighbors/connectivities/<run>.npz` holds UMAP's
fuzzy connectivities, which clustering reads, and `neighbors/distances/<run>.npz` the distances to each cell's other
neighbours.

```python
import scanpy as sc
import scipy.sparse as sp

adata = sc.read_h5ad("results/atlas/gex/atlas.gex.h5ad")   # its cells are in obs_names.txt's order
sc.tl.leiden(adata, adjacency=sp.load_npz("results/atlas/gex/neighbors/connectivities/pca.npz"))
```

Cell names are the dataset's own: barcodes are made unique once, at ingest (`--barcode_delimiter`), so every file
of a dataset, and every dataset holding the same sample, refers to the same names. Match by name, never by row
position.

## Starting from embeddings

A launch from an embeddings sheet (`--embeddings`) writes the same folders, by each row's `dir` (or, without one, the
dataset's name, with each `.` a level, then `/gex` or `/atac` when the sheet has both modalities for that name; the
rows of `atlas.shared.gex` and `atlas.shared.atac` share `atlas/`), with these differences:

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

## The report

`report.html`, at the top of `--outdir` (`--report`, on by default), is one self-contained page: every figure and
table is embedded, so it can be mailed or opened anywhere. It has a section per folder, in the order of the folders'
ids, with:

- the figures on the cells' coordinates (`plots/spatial/<colour>.png`, for a dataset with coordinates), under
  "Coordinates";
- the comparison figures (`plots/umap/<colour>.png` and `plots/tsne/<colour>.png`, as `--lowdim` asks): every run
  side by side, one figure per colour, under "UMAPs" and "t-SNEs";
- the scib table and scib-metrics' figure (with `--scib`);
- the kNN agreement table and heatmap (with `--scib`, two or more runs);

and, at the end, `runs.csv` as a table. It shows no run-level files: those are in the folders.

## Index files

`index/` lists the outputs of every dataset. A path column holds the published file's full path; `dir` is the
dataset's folder, relative to `--outdir`.

| File | Columns |
|---|---|
| `datasets.csv` | id, name, modality, samples (`;`-separated), dir, n_obs, n_batches, n_labels (distinct `--label_key` values among the labelled cells), adata (the counts object; for shared cells, the object that also holds the runs), summary (`inspect.json`) |
| `embeddings.csv` | id, run, dataset, modality, route, dir, key, umap_key and tsne_key (empty when `--lowdim` leaves the method out), embeddings (the slim object), embedding_npy, connectivities_npz, distances_npz, umap_npy and tsne_npy (empty likewise), adata (the counts object), params (the run's parameters, `key=value` pairs joined by `;`, sorted: what a launch from this sheet shows) |
| `processed.csv` | id (`<dataset>.<task>`), dataset, dir, task, steps, h5ad (the processed matrix); an empty file when no embedding read one |
| `models.csv` | id (`<dataset>.<task>`), dataset, dir, task, step, model (the model's folder); an empty file when no run trained one |
| `scib.csv` | id, dataset (the folder's: `atlas.gex`, or `atlas.shared` for shared cells), dir, table, figure (`--scib`) |
| `knn_agreement.csv` | id, dataset, dir, table, figure, as `scib.csv` (`--scib`, folders with two or more runs) |
| `assembled.csv` | id, dataset, dir, assembled (`--assemble`) |

A row of `embeddings.csv` is what nf-metacells needs for one run: the counts object (`adata`) and an embedding of the
same cells (`key` in `embeddings`). A pooled dataset's embedding is one object, assumed integrated; it is never split
per sample.

## Versions

`software_versions.yml` is the collated versions file of nf-core pipelines: each process with the tools it ran, then
the pipeline's and Nextflow's versions. GPU steps have processes of their own (`RAPIDSSINGLECELL_PCA`, `CUPY_LSI`:
[Routes and steps](routes.md#processes)).

```yaml
SCANPY_PCA:
  scanpy: 1.12.6
Workflow:
  cellgeni/nf-sc-embedding: 0.5.0
  Nextflow: 26.10.7
```

Nextflow's run reports are not written by default; add `-with-report`, `-with-timeline` or `-with-trace` to the
command line for them.
