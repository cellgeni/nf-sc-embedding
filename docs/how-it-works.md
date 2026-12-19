---
title: How it works
nav_order: 4
---

# How it works
{: .no_toc }

The words the other pages use (sample, dataset, route, run, task), and what the pipeline does with your two sheets.

1. TOC
{:toc}

## From two sheets to embeddings

```
samplesheet ─► samples ─► INGEST ─► DATASETS ─┐
                          10x → AnnData,      │ per sample, pooled, split;
                          cell metadata       │ each inspected (cells, batches, stored values)
runs sheet ──► runs (grids expanded) ─────────┤
                                              ▼
                     EMBED_GEX, EMBED_ATAC  one task per distinct setting, shared by the runs that agree
                                              │
                         ┌────────────────────┼─────────────────────┐
                         ▼                    ▼                     ▼
                    VISUALISE             EVALUATE              ASSEMBLE
                    UMAP per task,        scib-metrics,         one slim .h5ad per dataset,
                    figures per dataset   datasets with ≥ 2     a .npy per run
                                          batches
```

Both sheets are read and checked against each other before any task runs. The pipeline then works out every run
and the tasks it needs, and prints them. Everything after that is Nextflow channels: a dataset moves on as soon as
its own samples are ingested, and its figures and scores start as soon as its own runs are done.

## Samples, assays and datasets

A **sample** is one samplesheet `id`. Its files are read once, however many rows name it: the 10x inputs are
converted to AnnData, its cell metadata is attached, and its cells may be renamed (`--barcode_delimiter`). One
modality of one sample, read in, is an **assay** (`S1.gex`).

A **dataset** is the cells one set of embeddings is computed on, in one modality, named `<name>.<modality>`:

| Dataset | Made from | Example |
|---|---|---|
| a sample on its own | a row without `dataset` | `S1.gex` |
| pooled samples | rows that share a `dataset` value, concatenated in samplesheet order | `atlas.gex` (S1, S2, S3) |
| a split part | a one-row dataset with `split_by`, cut by the values of an obs column | `pbmc.D1.gex` |
| shared cells | a multiome dataset's two modalities, cut to the cells both have (`--multiome_mode`, default `shared`) | `atlas.shared.gex`, `atlas.shared.atac` |

Each dataset is inspected once: its number of cells, of batches (values of `--batch_key`), and of stored values,
which sets the memory of every step that loads its counts. A pooled dataset is one object: its embedding is computed
on all its cells together and never split per sample.

A dataset (or sample) whose rows give both modalities is **multiome**. By default its two modalities are embedded
on the cells they share, as two datasets with the same cells in the same order, whose runs sit together in one
folder; `--multiome_mode independent` embeds each modality on all of its own cells, in `gex/` and `atac/` folders,
and `all` does both ([Datasets](guides/datasets.md#multiome-datasets)).

## Routes, steps and runs

A **route** is an embedding method for one modality. Each of its runs is a chain of **steps**: a feature selection
and a normalisation, in either order, then the embedding, with a residual regression before it or a batch
integration after it when the runs sheet asks. A **multiome route** embeds a gex run and an atac run of a multiome
dataset's shared cells together, in one step ([Modality integration](methods/multiome/index.md)). A **spatial
route** also reads the cells' coordinates ([Spatial embedding](methods/spatial/index.md)). Each route has default
steps:

| Route | Default steps | Pages |
|---|---|---|
| `gex:pca` | `log1pnorm` → `hvg` → `pca` | [log1p(total)](methods/normalisation/log1p.md), [Highly variable genes](methods/selection/hvg.md), [PCA](methods/embedding/pca.md) |
| `atac:lsi` | `accessible` → `tfidf` → `lsi` | [Accessible features](methods/selection/accessible.md), [TF-IDF](methods/normalisation/tfidf.md), [LSI](methods/embedding/lsi.md) |
| `gex:scvi`, `gex:scanvi` | `log1pnorm` → `hvg` → `scvi` (→ `scanvi`), reading the counts of the selected genes | [scVI](methods/embedding/scvi.md), [scANVI](methods/embedding/scanvi.md) |
| `gex:resolvi`, `gex:scviva`, `gex:banksy` | `resolvi`; `scvi` → `scviva`; `log1pnorm` → `banksy`: every gene, with the cells' coordinates | [ResolVI](methods/spatial/resolvi.md), [scVIVA](methods/spatial/scviva.md), [BANKSY](methods/spatial/banksy.md) |
| `atac:spectral` | `accessible` → `tfidf` → `spectral` | the same, and [Spectral](methods/embedding/spectral.md) |
| `atac:peakvi` | `accessible` → `peakvi`, reading the counts of the selected peaks | [PeakVI](methods/embedding/peakvi.md) |
| `multiome:wnn`, `multiome:mofa`, `multiome:spectral`, `multiome:multivi` | `wnn`, `mofa`, `multispectral` or `multivi`, after the entry's `gex_run` and `atac_run` | [WNN](methods/multiome/wnn.md), [MOFA+](methods/multiome/mofa.md), [Joint spectral](methods/multiome/joint-spectral.md), [MultiVI](methods/multiome/multivi.md) |

A runs-sheet entry changes them with `normalize` (a normalisation or `none`), `select` (a selection or `none`) and
`select_on` (`counts` puts the selection before the normalisation, `normalized` after it)
([Feature selection](methods/selection/index.md#before-or-after-the-normalisation)), `regress` (obs columns to regress
out before a PCA), `scale` (`zscore` or `robust` scaling of each gene before a PCA, within the groups of `scale_by`)
and `integrate` (`harmony` after the embedding: [Batch correction](methods/batch-correction/index.md)).
Each step writes standard AnnData for the next; the matrix an embedding reads is published in `processed/`.

Routes are named for their method, not for a tool: `pca` runs scanpy on a CPU and rapids-singlecell on a GPU, and
the tool behind a step can change without renaming the route.

Each step reads a fixed set of parameters (`pca` reads `pca_n_comps`, `seed`, `pca_engine` and the counts key). A
runs-sheet entry fixes some of them or lists values to try; the others take the pipeline's parameters. Each
combination of an entry's lists is a **spec** (`pca_grid-01`), and a spec on one dataset is a **run**
(`atlas.gex.pca_grid-01`). Run names never contain parameter values: `runs.csv`, at the top of the results, maps each name to its values.

## Shared tasks

A **task** is one step on one dataset. Two runs that agree on a step's parameters, and on those of every step
before it, use the same task:

| Run | `hvg_n_top_genes` | `pca_n_comps` | Normalisation task | Selection task | PCA task |
|---|---|---|---|---|---|
| `pca` | 5000 | 50 | `log1pnorm` | `hvg-01` | `pca-01` |
| `pca_grid-01` | 2000 | 30 | `log1pnorm` | `hvg-02` | `pca-02` |
| `pca_grid-02` | 2000 | 50 | `log1pnorm` | `hvg-02` | `pca-03` |
| `pca_grid-03` | 5000 | 30 | `log1pnorm` | `hvg-01` | `pca-04` |
| `pca_grid-04` | 5000 | 50 | `log1pnorm` | `hvg-01` | `pca-01` |

Five runs need one normalisation task, two selection tasks and four PCA tasks per dataset. The two ATAC routes start
with the same selection and TF-IDF, so `lsi` and `spectral` share one `accessible` and one `tfidf` task. A task name is
numbered only when its step has more than one setting. The steps before a step are part of its setting, in order: a
selection on the counts and one on the normalised values are different tasks. The engine (`cpu` or `gpu`) is one of a
step's parameters, so a CPU run and a GPU run never share a task.

The UMAP and the scib score of a task are computed once too, and fanned out to every run that uses the task.

## After the embeddings

- **UMAP, t-SNE and figures** (`--lowdim`, both by default): a kNN graph, a UMAP and a t-SNE of every embedding
  task, then, per folder and method, one PNG per run and colour, and one comparison figure per colour with a panel
  per run ([Figures](guides/figures.md)).
- **scib-metrics** (`--scib`): every run of every dataset with two or more batches, against an unintegrated
  baseline computed from the same counts, and of every dataset with one batch whose cells have labels (the
  bio-conservation metrics); and the kNN agreement of each folder's runs ([Scoring with scib](guides/scib.md)).
- **Assembly:** per folder, one slim `.h5ad` with the cells' obs and every run's embedding and UMAP, without the
  counts (for shared cells, each modality's object with its runs' embeddings and UMAPs instead), and every embedding
  and UMAP as a numpy file ([Outputs](reference/outputs.md)).
- **Report** (`--report`, on by default): `report.html`, every folder's figures and scores on one page
  ([Outputs](reference/outputs.md#the-report)).

## Records and ids

Every item the pipeline passes between steps is a typed record that carries what later steps need: its dataset,
its folder, its parameters, the number of runs its dataset has. Every item has a unique id, built by joining parts
with `.`, which is why sample, dataset and run names never contain one:

| Item | Id | Example |
|---|---|---|
| sample | `<id>` | `S1` |
| dataset | `<name>.<modality>` | `atlas.gex`, `pbmc.D1.gex`, `atlas.shared.gex` |
| run | `<dataset>.<run>` | `atlas.gex.pca_grid-01` |
| task | `<dataset>.<step>[-NN]` | `atlas.gex.pca-02` |
| UMAP or t-SNE task | `<task>.umap`, `<task>.tsne` | `atlas.gex.pca-02.umap` |

Data between steps is standard AnnData: a prepared `.h5ad` for the steps that need counts, and a slim `.h5ad` (the
cell names and one obsm entry) for each embedding. Steps match cells by name, never by position. The
[Developers](developers/index.md) pages follow the channels in detail.
