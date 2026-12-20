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
| `route` | yes | `gex:pca`, `gex:scvi`, `gex:scanvi`, `gex:bivi`, `gex:resolvi`, `gex:scviva`, `gex:banksy`, `atac:lsi`, `atac:spectral`, `atac:peakvi`, `multiome:wnn`, `multiome:mofa`, `multiome:spectral` or `multiome:multivi` ([Routes and steps](routes.md)) |
| `name` | no | The run's name: letters, digits or `_`. Default: the route's embedding step (`pca`, `scvi`, `scanvi`, `bivi`, `resolvi`, `scviva`, `banksy`, `lsi`, `spectral`, `peakvi`, `wnn`, `mofa`, `multispectral`, `multivi`) |
| `datasets` | no | A list of glob patterns of dataset names, without the modality: `atlas`, `S?`, `pbmc.*`. Default: every dataset of the route's modality (a multiome route's: every dataset with shared cells) |
| `gex_run`, `atac_run` | multiome routes | The names of the gex run and the atac run a multiome route embeds together ([Multiome routes](#multiome-routes)) |
| `normalize` | no | The normalisation: `log1pnorm`, `pearson_residuals` or `pflog` (gex), `tfidf` (atac) or `none`. Default: the route's ([Steps](#steps)) |
| `select` | no | The feature selection: `hvg` (gex), `accessible` (atac) or `none`. Default: the route's |
| `select_on` | no | Where the selection runs: `counts` (before the normalisation) or `normalized` (after it). Default: the route's, or `counts` without a normalisation or with `pearson_residuals` or `pflog` (which take `counts` only) |
| `regress` | no | `gex:pca` only: obs columns to regress out of each gene before the PCA, joined by commas (`total_counts,n_genes_by_counts`), or `none` (the default) ([Residual regression](../methods/batch-correction/residuals.md)) |
| `scale` | no | `gex:pca` only: scale each gene before the PCA, `zscore` or `robust`, across all cells or within each group of `scale_by`, or `none` (the default) ([Scaling](../methods/batch-correction/scaling.md)) |
| `integrate` | no | A batch integration of the embedding: `harmony` or `none` (the default) ([Harmony](../methods/batch-correction/harmony.md)); not on the generative models, which correct for batches themselves |
| a parameter the run's steps read | no | A scalar is fixed for every run of the entry; a list is a grid axis. Left out, it takes the pipeline parameter of the same name |

The parameters each step reads:

| Step | Keys |
|---|---|
| `log1pnorm` | `gex_counts_key`, `log1pnorm_target_sum` |
| `pearson_residuals` | `gex_counts_key`, `pearson_residuals_theta`, `pearson_residuals_clip` |
| `pflog` | `gex_counts_key`, `pflog_alpha` |
| `hvg` | `gex_counts_key`, `hvg_flavor`, `hvg_n_top_genes`, `hvg_batch_key` |
| `pca` | `gex_counts_key`, `pca_n_comps`, `pca_engine`, `seed` |
| `tfidf` | `atac_counts_key`, `tfidf_scale_factor` |
| `accessible` | `atac_counts_key`, `accessible_n_features`, `accessible_filter_lower_quantile`, `accessible_filter_upper_quantile` |
| `lsi` | `atac_counts_key`, `lsi_n_comps`, `lsi_drop_first`, `lsi_engine`, `seed` |
| `spectral` | `atac_counts_key`, `spectral_n_comps`, `spectral_weighted_by_sd`, `spectral_engine`, `seed` |
| `regress` | `gex_counts_key`, `regress_engine` |
| `scale` | `gex_counts_key`, `scale_by`, `scale_max_value` |
| `harmony` | `harmony_batch_key`, `harmony_theta`, `harmony_max_iter`, `harmony_engine`, `seed` |
| `wnn` | `gex_run`, `atac_run`, `wnn_n_comps`, `seed` |
| `mofa` | `gex_run`, `atac_run`, `mofa_n_factors`, `seed` |
| `multispectral` | `gex_run`, `atac_run`, `gex_counts_key`, `atac_counts_key`, `multispectral_n_comps`, `multispectral_weighted_by_sd`, `seed` |
| `scvi` | `gex_counts_key`, `scvi_batch_key`, `scvi_categorical_covariate_keys`, `scvi_continuous_covariate_keys`, `scvi_n_latent`, `scvi_n_hidden`, `scvi_n_layers`, `scvi_dropout_rate`, `scvi_gene_likelihood`, `scvi_max_epochs`, `scvi_batch_size`, `scvi_lr`, `scvi_engine`, `seed` |
| `scanvi` | `scanvi_label_key`, `scanvi_max_epochs`, `scanvi_engine`, `seed` |
| `bivi` | `bivi_mode`, `bivi_batch_key`, `bivi_n_latent`, `bivi_n_hidden`, `bivi_n_layers`, `bivi_dropout_rate`, `bivi_max_epochs`, `bivi_batch_size`, `bivi_lr`, `bivi_engine`, `seed` |
| `resolvi` | `gex_counts_key`, `resolvi_batch_key`, `resolvi_n_neighbors`, `resolvi_n_latent`, `resolvi_n_hidden`, `resolvi_n_layers`, `resolvi_dropout_rate`, `resolvi_dispersion`, `resolvi_gene_likelihood`, `resolvi_max_epochs`, `resolvi_batch_size`, `resolvi_lr`, `resolvi_engine`, `seed` |
| `scviva` | `scviva_label_key`, `scviva_batch_key`, `scviva_k_nn`, `scviva_n_latent`, `scviva_n_hidden`, `scviva_n_layers`, `scviva_gene_likelihood`, `scviva_max_epochs`, `scviva_engine`, `seed` |
| `banksy` | `gex_counts_key`, `banksy_lambda`, `banksy_k_geom`, `banksy_max_m`, `banksy_n_comps`, `seed` |
| `peakvi` | `atac_counts_key`, `peakvi_batch_key`, `peakvi_n_hidden`, `peakvi_n_latent`, `peakvi_max_epochs`, `peakvi_engine`, `seed` |
| `multivi` | `gex_run`, `atac_run`, `gex_counts_key`, `atac_counts_key`, `multivi_batch_key`, `multivi_n_hidden`, `multivi_n_latent`, `multivi_max_epochs`, `multivi_engine`, `seed` |

[Parameters](parameters.md) gives each one's values and default. The spatial steps also read `--spatial_key` and
`--slice_key`, and `bivi` reads `--spliced_key` and `--unspliced_key`, which name the same things in every dataset
and are pipeline parameters only.

## Steps

`normalize`, `select` and `select_on` choose the steps before the embedding, `regress` adds a residual regression
and `scale` a scaling just before a PCA, and `integrate` a batch integration after the embedding. The entry's other keys must be read by
those steps:

| Route | Default steps | Default `normalize`, `select`, `select_on` |
|---|---|---|
| `gex:pca` | `log1pnorm` → `hvg` → `pca` | `log1pnorm`, `hvg`, `normalized` |
| `gex:scvi` | `log1pnorm` → `hvg` → `scvi` | `log1pnorm`, `hvg`, `normalized` |
| `gex:scanvi` | `log1pnorm` → `hvg` → `scvi` → `scanvi` | `log1pnorm`, `hvg`, `normalized` |
| `gex:bivi` | `log1pnorm` → `hvg` → `bivi` | `log1pnorm`, `hvg`, `normalized` |
| `atac:lsi` | `accessible` → `tfidf` → `lsi` | `tfidf`, `accessible`, `counts` |
| `atac:spectral` | `accessible` → `tfidf` → `spectral` | `tfidf`, `accessible`, `counts` |
| `atac:peakvi` | `accessible` → `peakvi` | `none`, `accessible`, `counts` |

- **`select_on: counts`** puts the selection first, on the counts; **`normalized`** puts it after the normalisation,
  on its output ([Feature selection](../methods/selection/index.md#before-or-after-the-normalisation)).
- **Without a normalisation** (`normalize: none`), `select_on` defaults to `counts`, and `normalized` is refused.
- **The dense normalisations** (`pearson_residuals`, `pflog`) store every value, so they write only the genes of a
  selection on the counts: `select_on` defaults to `counts` for them, and `normalized` is refused. Their totals,
  centring and overdispersion are still over every gene ([Pearson residuals](../methods/normalisation/pearson.md),
  [Shifted CLR](../methods/normalisation/shifted-clr.md)).
- **With `select: none`**, `select_on` is not read: an entry that gives it is refused.
- **`hvg`'s `seurat` and `cell_ranger` flavours** select on log-normalised values, so a run with either and
  `select_on: counts` is refused: use `seurat_v3`, `seurat_v3_paper` or `pearson_residuals`, or `select_on:
  normalized` (not with a dense normalisation). A `normalize: pearson_residuals` or `pflog` run that selects genes
  therefore sets `hvg_flavor`.
- **`regress`** puts a `regress` step between the last step before the PCA and the PCA, which then reads its
  residuals. It reads the normalised values (the counts with `normalize: none`), and the columns from the dataset's
  obs: `total_counts` and `n_genes_by_counts` are computed from the counts when the obs has no such column. Several
  columns must all be numeric; one categorical column (a batch) is allowed alone. A list (`regress: [none,
  total_counts]`) is a grid axis.
- **`scale`** puts a `scale` step just before the PCA (after the regression, if any), which then reads its scaled
  values: `zscore` divides each gene's deviation from its mean by its standard deviation, `robust` its deviation from
  its median by its MAD (times 1.4826). `scale_by` names an obs column whose groups are scaled separately (default:
  all cells together), and `scale_max_value` (default 10) clips the result. `scale_by` and `scale_max_value` are read
  only by runs that scale.
- **`integrate: harmony`** puts a `harmony` step after the embedding, which corrects it for the obs column
  `harmony_batch_key` (default: `--batch_key`). `integrate: [none, harmony]` makes one run plain and one corrected,
  which share every task up to the embedding. It is for `gex:pca`, `gex:banksy`, `atac:lsi` and `atac:spectral`: the
  generative models (`gex:scvi`, `gex:scanvi`, `gex:bivi`, `gex:resolvi`, `gex:scviva`, `atac:peakvi`) correct for
  batches themselves, through their batch key, and refuse it.
- **The generative models read the counts** (`scvi`, `scanvi`, `bivi`, `peakvi`), in the features the step before them
  selects, so a normalisation serves them only for a selection on its values: a run that normalises and selects on
  the counts, or does not select, is refused. `gex:scvi` and `gex:scanvi` at their defaults share `gex:pca`'s tasks;
  `normalize: none` with `hvg_flavor: seurat_v3` selects on the counts instead.
- **A `gex:scanvi` run has an `scvi` step,** which reads the `scvi_*` parameters: a `gex:scvi` run with the same
  values shares its model, and the scANVI step continues it.
- **A run reads the parameters of its steps.** An entry that sets a parameter none of its runs reads is refused:
  `log1pnorm_target_sum` with `normalize: none`, `hvg_flavor` with `select: none`, `harmony_theta` without
  `integrate: harmony`.

## Multiome routes

A multiome route (`multiome:wnn`, `multiome:mofa`, `multiome:spectral`, `multiome:multivi`) embeds a multiome dataset's two modalities
together, on its shared cells ([Datasets](../guides/datasets.md#multiome-datasets)). Its entry names a gex run and an
atac run of the same sheet, whose products it reads:

```yaml
- route: gex:pca
- route: atac:lsi
- route: multiome:wnn             # wnn, from pca and lsi
  gex_run: pca
  atac_run: lsi
- route: multiome:spectral        # multispectral_k-01 (20), -02 (40), from pca's genes and lsi's peaks
  name: multispectral_k
  gex_run: pca
  atac_run: lsi
  multispectral_n_comps: [20, 40]
```

- **`gex_run` and `atac_run` are required,** and each must name a run of its modality (not a grid's base name: one
  of its runs, `pca_grid-03`). A list is not allowed.
- **A multiome entry has no chain keys:** `normalize`, `select`, `select_on`, `regress`, `scale` and `integrate` are refused,
  since its gex and atac runs chain their own steps.
- **It runs on every dataset with shared cells** that its `datasets` patterns match, and where its gex and atac runs
  run too: give the three the same `datasets`.
- **Its runs are runs of the shared folder,** with ids `<name>.shared.gex.<run>`
  ([Routes and steps](routes.md#ids)).

## Run names

- **An entry makes one run per combination of its lists' values** (the cartesian product). With one combination,
  the run is named `name`; with more, `<name>-01`, `<name>-02`, …, numbered across every combination.
  `normalize`, `select`, `select_on`, `regress`, `scale` and `integrate` change slowest, in that order; then the parameters
  of each combination's steps, in the order of the lists, the last one changing fastest. `datasets` is a filter, not
  an axis.
- **Without a `name`,** the run is named after the route's embedding step, with `_regress`, `_scale` and `_harmony`
  when every run of the entry regresses, scales or integrates: `pca_regress`, `pca_scale`, `lsi_harmony`.
  `multiome:spectral`'s runs are named `multispectral`, since `spectral` names the ATAC route's.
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
- route: gex:pca                  # pca_harmony-01 (plain), -02 (Harmony, sharing -01's PCA)
  name: pca_harmony
  integrate: [none, harmony]
- route: gex:pca                  # pca_regress: log1pnorm → hvg → regress → pca
  regress: total_counts,n_genes_by_counts
- route: gex:scvi                 # scvi_latent-01 (10), -02 (30): scVI on pca's genes
  name: scvi_latent
  scvi_n_latent: [10, 30]
```

The same in JSON:

```json
[
  {"route": "gex:pca"},
  {"route": "gex:pca", "name": "pca_grid", "hvg_n_top_genes": [2000, 5000], "pca_n_comps": [30, 50]},
  {"route": "atac:spectral", "datasets": ["atlas"], "spectral_engine": "gpu"},
  {"route": "gex:pca", "name": "pca_order", "hvg_flavor": "seurat_v3", "select_on": ["counts", "normalized"]},
  {"route": "gex:pca", "name": "pca_harmony", "integrate": ["none", "harmony"]},
  {"route": "gex:pca", "regress": "total_counts,n_genes_by_counts"},
  {"route": "gex:scvi", "name": "scvi_latent", "scvi_n_latent": [10, 30]}
]
```

## Checks

At launch, before any task runs, the pipeline stops on:

- an unknown route, a key none of the entry's runs reads, or a value of the wrong type (so a typo never runs);
- a `normalize` or `select` value of another modality, or a combination the [Steps](#steps) rules refuse (a
  generative model after a normalisation it would not read);
- `regress` or `scale` on a route other than `gex:pca`, a `regress` value with a quote or an empty column name, or a
  `scale` value other than `zscore`, `robust` and `none`;
- two entries that make the same run name, even of different modalities: give each a `name`;
- a run named `pca_baseline` or `lsi_baseline`, the names of scib's baselines ([Scoring with scib](../guides/scib.md));
- a route whose modality no samplesheet row has, or a samplesheet modality without a route;
- a `datasets` pattern that matches no dataset of the route's modality. The parts of a split dataset are
  `<dataset>.<value>`, so `pbmc` does not match them but `pbmc.*` does;
- a multiome dataset with shared cells that no run of one of its modalities applies to;
- a multiome entry without `gex_run` or `atac_run`, one whose `gex_run` is not a gex run of the sheet (or `atac_run`
  an atac run), or `gex_run` or `atac_run` on another route;
- a multiome route when no dataset has shared cells, and a dataset where a multiome run applies but its `gex_run` or
  `atac_run` does not.

A run that integrates batches leaves out the datasets whose batch column (`--batch_key`) has one value, with a
warning: there is nothing to correct. The regression and scaling steps stop their task on a column the dataset does
not have, or on missing values in one (and the scaling on a `scale_by` group of one cell), and so do the generative models on their batch, covariate and (scANVI) label columns, and
on counts that are not whole numbers. scANVI keeps cells without a label.
