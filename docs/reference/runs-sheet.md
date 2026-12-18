---
title: Runs sheet
parent: Reference
nav_order: 3
---

# Runs sheet
{: .no_toc }

`--runs`: a YAML or JSON list with one entry per route, each with fixed values and grid axes. The schema is
[`assets/schema_runs.json`](https://github.com/cellgeni/nf-sc-embedding/blob/main/assets/schema_runs.json);
[Runs and grids](../guides/runs.md) shows how to use it.

1. TOC
{:toc}

## Keys

| Key | Required | Value |
|---|---|---|
| `route` | yes | `gex:pca`, `atac:lsi` or `atac:spectral` ([Routes and steps](routes.md)) |
| `name` | no | The run's name: letters, digits or `_`. Default: the route without its modality (`pca`, `lsi`, `spectral`) |
| `datasets` | no | A list of glob patterns of dataset names, without the modality: `atlas`, `S?`, `pbmc.*`. Default: every dataset of the route's modality |
| `normalize` | no | The normalisation: `log1pnorm` (gex), `tfidf` (atac) or `none`. Default: the route's ([Steps](#steps)) |
| `select` | no | The feature selection: `hvg` (gex), `accessible` (atac) or `none`. Default: the route's |
| `select_on` | no | Where the selection runs: `counts` (before the normalisation) or `normalized` (after it). Default: the route's, or `counts` without a normalisation |
| a parameter the run's steps read | no | A scalar is fixed for every run of the entry; a list is a grid axis. Left out, it takes the pipeline parameter of the same name |

The parameters each step reads:

| Step | Keys |
|---|---|
| `log1pnorm` | `gex_counts_key`, `log1pnorm_target_sum` |
| `hvg` | `gex_counts_key`, `hvg_flavor`, `hvg_n_top_genes`, `hvg_batch_key` |
| `pca` | `gex_counts_key`, `pca_n_comps`, `pca_scale`, `pca_engine`, `seed` |
| `tfidf` | `atac_counts_key`, `tfidf_scale_factor` |
| `accessible` | `atac_counts_key`, `accessible_n_features`, `accessible_filter_lower_quantile`, `accessible_filter_upper_quantile` |
| `lsi` | `atac_counts_key`, `lsi_n_comps`, `lsi_drop_first`, `lsi_engine`, `seed` |
| `spectral` | `atac_counts_key`, `spectral_n_comps`, `spectral_weighted_by_sd`, `spectral_engine`, `seed` |

[Parameters](parameters.md) gives each one's values and default.

## Steps

`normalize`, `select` and `select_on` choose the steps before the embedding, and the entry's other keys must be read
by them:

| Route | Default steps | Default `normalize`, `select`, `select_on` |
|---|---|---|
| `gex:pca` | `log1pnorm` → `hvg` → `pca` | `log1pnorm`, `hvg`, `normalized` |
| `atac:lsi` | `accessible` → `tfidf` → `lsi` | `tfidf`, `accessible`, `counts` |
| `atac:spectral` | `accessible` → `tfidf` → `spectral` | `tfidf`, `accessible`, `counts` |

- **`select_on: counts`** puts the selection first, on the counts; **`normalized`** puts it after the normalisation,
  on its output ([Feature selection](../methods/selection/index.md#before-or-after-the-normalisation)).
- **Without a normalisation** (`normalize: none`), `select_on` defaults to `counts`, and `normalized` is refused.
- **With `select: none`**, `select_on` is not read: an entry that gives it is refused.
- **`hvg`'s `seurat` and `cell_ranger` flavours** select on log-normalised values, so a run with either and
  `select_on: counts` is refused: use `seurat_v3` or `seurat_v3_paper`, or `select_on: normalized`.
- **A run reads the parameters of its steps.** An entry that sets a parameter none of its runs reads is refused:
  `log1pnorm_target_sum` with `normalize: none`, `hvg_flavor` with `select: none`.

## Run names

- **An entry makes one run per combination of its lists' values** (the cartesian product). With one combination,
  the run is named `name`; with more, `<name>-01`, `<name>-02`, …, numbered across every combination.
  `normalize`, `select` and `select_on` change slowest, in that order; then the parameters of each combination's
  steps, in the order of the lists, the last one changing fastest. `datasets` is a filter, not an axis.
- **Each combination of steps has its own axes:** a parameter list multiplies only the combinations whose steps read
  it. `normalize: [log1pnorm, none]` with `log1pnorm_target_sum: [1e4, 1e6]` makes three runs, not four.
- **Every run of an entry runs on every dataset its `datasets` patterns match.** A run's id is
  `<dataset>.<run>`: `atlas.gex.pca_grid-03`, or `atlas.shared.gex.pca_grid-03` on a multiome dataset's shared
  cells ([Datasets](../guides/datasets.md#multiome-datasets)). Patterns match the dataset's name, so `atlas` matches
  `atlas.gex`, `atlas.shared.gex` and their ATAC.
- **Run names are unique across modalities:** a shared folder holds the runs of both.
- **`runs.csv`**, at the top of the results, maps each run name to its route, its `datasets`, its steps and the
  value of every parameter.

```yaml
- route: gex:pca                  # pca
- route: gex:pca                  # pca_grid-01 (2000, 30), -02 (2000, 50), -03 (5000, 30), -04 (5000, 50)
  name: pca_grid
  hvg_n_top_genes: [2000, 5000]
  pca_n_comps: [30, 50]
- route: atac:spectral            # spectral, on the pooled dataset only, on the GPU
  datasets: [atlas]
  spectral_engine: gpu
- route: gex:pca                  # pca_order-01 (hvg → log1pnorm → pca), -02 (log1pnorm → hvg → pca)
  name: pca_order
  hvg_flavor: seurat_v3
  select_on: [counts, normalized]
```

The same in JSON:

```json
[
  {"route": "gex:pca"},
  {"route": "gex:pca", "name": "pca_grid", "hvg_n_top_genes": [2000, 5000], "pca_n_comps": [30, 50]},
  {"route": "atac:spectral", "datasets": ["atlas"], "spectral_engine": "gpu"},
  {"route": "gex:pca", "name": "pca_order", "hvg_flavor": "seurat_v3", "select_on": ["counts", "normalized"]}
]
```

## Checks

At launch, before any task runs, the pipeline stops on:

- an unknown route, a key none of the entry's runs reads, or a value of the wrong type (so a typo never runs);
- a `normalize` or `select` value of another modality, or a combination the [Steps](#steps) rules refuse;
- two entries that make the same run name, even of different modalities: give each a `name`;
- a run named `pca_baseline` or `lsi_baseline`, the names of scib's baselines ([Scoring with scib](../guides/scib.md));
- a route whose modality no samplesheet row has, or a samplesheet modality without a route;
- a `datasets` pattern that matches no dataset of the route's modality. The parts of a split dataset are
  `<dataset>.<value>`, so `pbmc` does not match them but `pbmc.*` does;
- a multiome dataset with shared cells that no run of one of its modalities applies to.
