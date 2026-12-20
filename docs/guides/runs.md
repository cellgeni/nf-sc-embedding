---
title: Runs and grids
parent: Guides
nav_order: 2
---

# Runs and grids
{: .no_toc }

The runs sheet lists the embeddings to compute. Grids compare parameter values, and runs that agree on a step
share its task.

1. TOC
{:toc}

## One entry per route

```yaml
- route: gex:pca                  # required: gex:pca, atac:lsi, atac:spectral or a multiome route
  name: pca_hvg                   # the run name (default: the route's embedding step, here pca)
  datasets: [atlas, 'S*']         # glob patterns of dataset names (default: every dataset of the modality)
  hvg_n_top_genes: [2000, 5000]   # a list is a grid axis
  pca_n_comps: [30, 50]
  scale: zscore                   # a scalar is fixed: here a scaling step before the PCA
  pca_engine: gpu                 # engines too, e.g. to compare CPU and GPU
```

- **Keys** are the pipeline parameters the run's steps read ([Routes and steps](../reference/routes.md)), and
  `normalize`, `select` and `select_on`, which choose those steps ([below](#normalisation-and-feature-selection)). A
  key no run of the entry reads is an error, so a typo stops the run before it starts.
- **Missing keys** take the pipeline parameter of the same name: `--pca_n_comps 30` on the command line changes every
  entry that does not set it.
- **`datasets`** matches dataset names without their modality: `atlas`, `S*`, and `pbmc.*` for the parts of a
  dataset split by `split_by`. A pattern that matches no dataset is an error.
- **Generative models** (`gex:scvi`, `gex:scanvi`, `gex:bivi`, `gex:resolvi`, `gex:scviva`, `atac:peakvi`) read the
  counts in the features their selection keeps (`gex:bivi` the unspliced and spliced counts, `--unspliced_key` and
  `--spliced_key`), train on the GPU by default, and publish their model
  ([Outputs](../reference/outputs.md#models)).
- **Spatial routes** (`gex:resolvi`, `gex:scviva`, `gex:banksy`) read the cells' coordinates (`--spatial_key`) and
  find neighbours within each section (`--slice_key`); they read every gene by default. A dataset they apply to must
  have coordinates: keep them off the others with `datasets` ([Spatial embedding](../methods/spatial/index.md)).
- **Multiome routes** (`multiome:wnn`, `multiome:mofa`, `multiome:spectral`, `multiome:multivi`) embed a multiome dataset's two
  modalities together, on its shared cells, from a gex run and an atac run the entry names with `gex_run` and
  `atac_run` ([Modality integration](../methods/multiome/index.md)).

## Grids

Each entry runs the cartesian product of its lists. The entry above makes four runs on each of its datasets:

| Run | `hvg_n_top_genes` | `pca_n_comps` |
|---|---|---|
| `pca_hvg-01` | 2000 | 30 |
| `pca_hvg-02` | 2000 | 50 |
| `pca_hvg-03` | 5000 | 30 |
| `pca_hvg-04` | 5000 | 50 |

Runs are numbered in the order of the lists; `runs.csv`, at the top of the results, maps each name to its route and
every value. Names
never contain values, so a float never ends up in a folder name.

Two entries may not make the same run name: give each a `name`. To compare routes, list them as separate entries.

## Normalisation and feature selection

Each run normalises and selects features before its embedding, by its route's defaults: `log1pnorm` → `hvg` → `pca`
for `gex:pca`, `accessible` → `tfidf` → the embedding for the ATAC routes. Three keys change that per entry:

| Key | Values | |
|---|---|---|
| `normalize` | `log1pnorm`, `pearson_residuals`, `pflog` (gex), `tfidf` (atac), `none` | the normalisation, or none: the embedding reads the counts |
| `select` | `hvg` (gex), `accessible` (atac), `none` | the feature selection, or none: every feature |
| `select_on` | `counts`, `normalized` | the selection before the normalisation, on the counts, or after it |

They can be grid axes, which expand before the parameters:

```yaml
- route: atac:lsi
  name: lsi_order
  select_on: [counts, normalized]   # lsi_order-01: accessible → tfidf → lsi; -02: tfidf → accessible → lsi
- route: atac:lsi
  name: lsi_counts
  normalize: none                   # accessible → lsi: the SVD of the selected peaks' counts
```

`select_on: normalized` needs a normalisation, so a grid of `normalize: [tfidf, none]` and
`select_on: [counts, normalized]` is refused: give the combination without a normalisation its own entry.
[Feature selection](../methods/selection/index.md) explains what each order computes, and the
[Runs sheet](../reference/runs-sheet.md#steps) lists every rule.

## Batch correction

Two more keys add a step to a run, and can be grid axes too:

| Key | Values | |
|---|---|---|
| `integrate` | `harmony`, `none` | [Harmony](../methods/batch-correction/harmony.md) on the run's embedding, for the batch column `harmony_batch_key` (default `--batch_key`); PCA, BANKSY, LSI and spectral only: the generative models correct for batches themselves |
| `regress` | obs columns joined by commas, `none` (gex) | a [residual regression](../methods/batch-correction/residuals.md) of those columns before the PCA |

```yaml
- route: gex:pca
  name: pca_harmony
  integrate: [none, harmony]        # pca_harmony-01 plain, -02 corrected: one PCA, one Harmony task
- route: gex:pca
  regress: total_counts,n_genes_by_counts   # pca_regress: log1pnorm → hvg → regress → pca
```

A run that integrates leaves out the datasets with one batch (a sample on its own), with a warning. With `--scib`,
the corrected runs are scored against the same unintegrated baseline as the others
([Scoring with scib](scib.md)).

## Shared tasks

A step runs once per dataset for each distinct set of values of its parameters and of the steps before it:

- the four runs above need one normalisation task, two selection tasks (one per `hvg_n_top_genes`) and four PCA
  tasks per dataset;
- an entry at the defaults next to a grid that contains the defaults costs nothing more;
- `atac:lsi` and `atac:spectral` with the same `accessible_*` and `tfidf_scale_factor` values share one feature
  selection and one TF-IDF;
- a selection on the counts and one on the normalised values are different tasks, even with the same parameters.

The log lists every run and its tasks before any work starts ([How it works](../how-it-works.md#shared-tasks)).
UMAPs and scib scores are per task too: two runs that share their last task share its UMAP and its score.

## Checks before the run

The runs sheet and the samplesheet must agree:

- every route has data: a runs sheet with an `atac` route needs an `atac` input;
- every modality of the samplesheet has a route;
- every `datasets` pattern matches a dataset of its route's modality.

Every problem is listed before any task runs ([Getting started](../getting-started.md#when-the-pipeline-refuses-the-sheets)).

## Example: an HVG comparison

From the [Highly variable genes](../methods/selection/hvg.md) page's PBMC10K run, the three highly variable gene
flavours, each followed by the same PCA:

```yaml
- route: gex:pca                  # seurat, the default
- route: gex:pca
  name: pca_seurat_v3
  hvg_flavor: seurat_v3
- route: gex:pca
  name: pca_cell_ranger
  hvg_flavor: cell_ranger
```

One normalisation task, three selection tasks, three PCA tasks, three UMAPs and one comparison figure with a panel
per run.
