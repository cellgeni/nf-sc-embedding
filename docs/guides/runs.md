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
- route: gex:pca                  # required: gex:pca, atac:lsi or atac:spectral
  name: pca_hvg                   # the run name (default: the route without its modality, here pca)
  datasets: [atlas, 'S*']         # glob patterns of dataset names (default: every dataset of the modality)
  hvg_n_top_genes: [2000, 5000]   # a list is a grid axis
  pca_n_comps: [30, 50]
  pca_scale: true                 # a scalar is fixed
  pca_engine: gpu                 # engines too, e.g. to compare CPU and GPU
```

- **Keys** are the pipeline parameters the route's steps read ([Routes and steps](../reference/routes.md)). A key
  the route does not read is an error, so a typo stops the run before it starts.
- **Missing keys** take the pipeline parameter of the same name: `--pca_n_comps 30` on the command line changes every
  entry that does not set it.
- **`datasets`** matches dataset names without their modality: `atlas`, `S*`, and `pbmc.*` for the parts of a
  dataset split by `split_by`. A pattern that matches no dataset is an error.

## Grids

Each entry runs the cartesian product of its lists. The entry above makes four runs on each of its datasets:

| Run | `hvg_n_top_genes` | `pca_n_comps` |
|---|---|---|
| `pca_hvg-01` | 2000 | 30 |
| `pca_hvg-02` | 2000 | 50 |
| `pca_hvg-03` | 5000 | 30 |
| `pca_hvg-04` | 5000 | 50 |

Runs are numbered in the order of the lists; `index/runs.csv` maps each name to its route and every value. Names
never contain values, so a float never ends up in a folder name.

Two entries may not make the same run name: give each a `name`. To compare routes, list them as separate entries.

## Shared tasks

A step runs once per dataset for each distinct set of values of its parameters and of the steps before it:

- the four runs above need two preprocessing tasks (one per `hvg_n_top_genes`) and four PCA tasks per dataset;
- an entry at the defaults next to a grid that contains the defaults costs nothing more;
- `atac:lsi` and `atac:spectral` with the same `select_*` values share one feature selection.

The log lists every run and its tasks before any work starts ([How it works](../how-it-works.md#shared-tasks)).
UMAPs and scib scores are per task too: two runs that share their last task share its UMAP and its score.

## Checks before the run

The runs sheet and the samplesheet must agree:

- every route has data: a runs sheet with an `atac` route needs an `atac` input;
- every modality of the samplesheet has a route;
- every `datasets` pattern matches a dataset of its route's modality.

Every problem is listed before any task runs ([Getting started](../getting-started.md#when-the-pipeline-refuses-the-sheets)).

## Example: an HVG comparison

From the [log1p(total)](../normalisation/gex/log1p.md) page's PBMC10K run, the three highly variable gene flavours,
each followed by the same PCA:

```yaml
- route: gex:pca                  # seurat, the default
- route: gex:pca
  name: pca_seurat_v3
  hvg_flavor: seurat_v3
- route: gex:pca
  name: pca_cell_ranger
  hvg_flavor: cell_ranger
```

Three preprocessing tasks, three PCA tasks, three UMAPs and one comparison figure with a panel per run.
