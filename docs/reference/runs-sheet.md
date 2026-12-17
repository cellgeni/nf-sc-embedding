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
| a parameter the route reads | no | A scalar is fixed for every run of the entry; a list is a grid axis. Left out, it takes the pipeline parameter of the same name |

The parameters each route reads:

| Route | Keys |
|---|---|
| `gex:pca` | `gex_counts_key`, `normalize_target_sum`, `hvg_flavor`, `hvg_n_top_genes`, `hvg_batch_key`, `preprocess_engine`, `pca_n_comps`, `pca_scale`, `pca_engine`, `seed` |
| `atac:lsi` | `atac_counts_key`, `select_n_features`, `select_filter_lower_quantile`, `select_filter_upper_quantile`, `tfidf_scale_factor`, `lsi_n_comps`, `lsi_drop_first`, `lsi_engine`, `seed` |
| `atac:spectral` | `atac_counts_key`, `select_n_features`, `select_filter_lower_quantile`, `select_filter_upper_quantile`, `spectral_n_comps`, `spectral_distance_metric`, `spectral_sample_size`, `spectral_weighted_by_sd`, `spectral_engine`, `seed` |

[Parameters](parameters.md) gives each one's values and default.

## Run names

- **An entry makes one run per combination of its lists' values** (the cartesian product). With one combination,
  the run is named `name`; with more, `<name>-01`, `<name>-02`, …, in the order of the lists, the last one changing
  fastest. `datasets` is a filter, not an axis.
- **Every run of an entry runs on every dataset its `datasets` patterns match.** A run's id is
  `<dataset>.<run>`: `atlas.gex.pca_grid-03`.
- **`index/runs.csv`** maps each run name to its route, its `datasets`, its steps and the value of every parameter.

```yaml
- route: gex:pca                  # pca
- route: gex:pca                  # pca_grid-01 (2000, 30), -02 (2000, 50), -03 (5000, 30), -04 (5000, 50)
  name: pca_grid
  hvg_n_top_genes: [2000, 5000]
  pca_n_comps: [30, 50]
- route: atac:spectral            # spectral, on the pooled dataset only, on the GPU
  datasets: [atlas]
  spectral_engine: gpu
```

The same in JSON:

```json
[
  {"route": "gex:pca"},
  {"route": "gex:pca", "name": "pca_grid", "hvg_n_top_genes": [2000, 5000], "pca_n_comps": [30, 50]},
  {"route": "atac:spectral", "datasets": ["atlas"], "spectral_engine": "gpu"}
]
```

## Checks

At launch, before any task runs, the pipeline stops on:

- an unknown route, a key the route does not read, or a value of the wrong type (so a typo never runs);
- two entries of the same modality that make the same run name: give each a `name`;
- a run named `pca_baseline` or `lsi_baseline`, the names of scib's baselines ([Scoring with scib](../guides/scib.md));
- a route whose modality no samplesheet row has, or a samplesheet modality without a route;
- a `datasets` pattern that matches no dataset of the route's modality. The parts of a split dataset are
  `<dataset>.<value>`, so `pbmc` does not match them but `pbmc.*` does.
