---
title: Routes and steps
parent: Reference
nav_order: 5
---

# Routes and steps
{: .no_toc }

A route names an embedding; each of its runs chains up to six steps: a feature selection and a normalisation,
which the runs sheet chooses and places, a residual regression and a scaling (`gex:pca`), the embedding, and a batch
integration.
`gex:scanvi` and `gex:scviva` put an scVI model before their embedding, which continues it. A multiome route has one step, which embeds
a gex run and an atac run together. A run is a route with one chain and one
set of parameter values on one dataset ([How it works](../how-it-works.md)). The lists here are `routeEmbedding()`,
`modalitySteps()`, `routeDefaults()` and `stepParams()` in
[`workflows/routes.nf`](https://github.com/cellgeni/nf-sc-embedding/blob/main/workflows/routes.nf).

1. TOC
{:toc}

## Routes

| Route | Default steps | Embedding | Explained in |
|---|---|---|---|
| `gex:pca` | `log1pnorm` → `hvg` → `pca` | `X_<run>`, cells × `pca_n_comps` | [log1p(total)](../methods/normalisation/log1p.md), [Highly variable genes](../methods/selection/hvg.md), [PCA](../methods/embedding/pca.md) |
| `gex:scvi` | `log1pnorm` → `hvg` → `scvi` | `X_<run>`, cells × `scvi_n_latent` | [Highly variable genes](../methods/selection/hvg.md), [scVI](../methods/embedding/scvi.md), [scVI integration](../methods/batch-correction/scvi.md) |
| `gex:scanvi` | `log1pnorm` → `hvg` → `scvi` → `scanvi` | `X_<run>`, cells × `scvi_n_latent` | [scANVI](../methods/embedding/scanvi.md) |
| `gex:bivi` | `log1pnorm` → `hvg` → `bivi` | `X_<run>`, cells × `bivi_n_latent` | [biVI](../methods/embedding/bivi.md) |
| `gex:resolvi` | `resolvi` (every gene's counts) | `X_<run>`, cells × `resolvi_n_latent` | [ResolVI](../methods/spatial/resolvi.md) |
| `gex:scviva` | `scvi` → `scviva` (every gene's counts) | `X_<run>`, cells × `scviva_n_latent` | [scVIVA](../methods/spatial/scviva.md) |
| `gex:banksy` | `log1pnorm` → `banksy` (every gene) | `X_<run>`, cells × `banksy_n_comps` | [BANKSY](../methods/spatial/banksy.md) |
| `atac:lsi` | `accessible` → `tfidf` → `lsi` | `X_<run>`, cells × `lsi_n_comps` | [Accessible features](../methods/selection/accessible.md), [TF-IDF](../methods/normalisation/tfidf.md), [LSI](../methods/embedding/lsi.md) |
| `atac:spectral` | `accessible` → `tfidf` → `spectral` | `X_<run>`, cells × up to `spectral_n_comps` | [Accessible features](../methods/selection/accessible.md), [TF-IDF](../methods/normalisation/tfidf.md), [Spectral](../methods/embedding/spectral.md) |
| `atac:peakvi` | `accessible` → `peakvi` | `X_<run>`, cells × `peakvi_n_latent` | [Accessible features](../methods/selection/accessible.md), [PeakVI](../methods/embedding/peakvi.md) |
| `multiome:wnn` | `wnn`, after its `gex_run` and `atac_run` | `X_<run>`, cells × `wnn_n_comps`, and the WNN graph as its kNN graph | [WNN](../methods/multiome/wnn.md) |
| `multiome:mofa` | `mofa`, after its `gex_run` and `atac_run` | `X_<run>`, cells × `mofa_n_factors` | [MOFA+](../methods/multiome/mofa.md) |
| `multiome:spectral` | `multispectral`, after its `gex_run` and `atac_run` | `X_<run>`, cells × up to `multispectral_n_comps` | [Joint spectral](../methods/multiome/joint-spectral.md) |
| `multiome:multivi` | `multivi`, after its `gex_run` and `atac_run` | `X_<run>`, cells × `multivi_n_latent` | [MultiVI](../methods/multiome/multivi.md) |

The embedding is stored in each dataset's slim object under `X_<run>` and written to `embeddings/runs/<run>.npy`
([Outputs](outputs.md)). Runs that agree on a step and the steps before it share its task: `atac:lsi` and
`atac:spectral` at their defaults select peaks and compute the TF-IDF once.

A multiome route runs on a multiome dataset's shared cells, where its runs-sheet entry's `gex_run` and `atac_run` (the
names of a gex run and an atac run of the sheet) have run; its step reads their products, and its run belongs to the
folder, listed with the gex dataset ([Modality integration](../methods/multiome/index.md)).

The spatial routes (`gex:resolvi`, `gex:scviva`, `gex:banksy`) also read the cells' coordinates
(`obsm[--spatial_key]`) and find neighbours within each section (`--slice_key`); a dataset they apply to must have
coordinates, or the launch stops. They read every gene by default, as spatial panels are chosen in advance
([Spatial embedding](../methods/spatial/index.md)).

The generative models (`scvi`, `scanvi`, `bivi`, `resolvi`, `scviva`, `peakvi`, `multivi`) read the counts, in the
features of the matrix the step before them wrote: at their defaults, `gex:scvi`, `gex:scanvi` and `gex:bivi` model the
counts of the genes `gex:pca` selects, and share its `log1pnorm` and `hvg` tasks. A normalisation is useful to them only for a selection on its values, so a run
that normalises without selecting afterwards is refused. Each trained model is published in its folder's
`models/tasks/` ([Outputs](outputs.md#models)). A `gex:scanvi` or `gex:scviva` run continues the scVI model of its
`scvi_*` parameters, which a `gex:scvi` run of the same steps and parameters shares.

## A run's steps

The runs sheet's `normalize`, `select` and `select_on` choose the steps before the embedding; an entry that leaves
them out gets its route's defaults (the table above).

| Key | gex | atac | |
|---|---|---|---|
| `normalize` | `log1pnorm`, `pearson_residuals`, `pflog` or `none` | `tfidf` or `none` | the normalisation |
| `select` | `hvg` or `none` | `accessible` or `none` | the feature selection |
| `select_on` | `counts` or `normalized` | `counts` or `normalized` | where the selection runs: before the normalisation, on the counts, or after it |
| `regress` | obs columns joined by commas, or `none` | | a residual regression just before the PCA |
| `scale` | `zscore`, `robust` or `none` | | a scaling of each gene just before the PCA (after the regression) |
| `integrate` | `harmony` or `none` | `harmony` or `none` | a batch integration of the embedding |

A run's steps are, in order: the selection if it runs on the counts, the normalisation, the selection if it runs on
the normalised values, the regression, the scaling, the embedding, then the integration. `none` leaves a step out;
`regress`, `scale` and `integrate` default to `none`.

| Entry | Steps |
|---|---|
| `route: gex:pca` | `log1pnorm` → `hvg` → `pca` |
| `route: gex:pca`, `hvg_flavor: seurat_v3`, `select_on: counts` | `hvg` → `log1pnorm` → `pca` |
| `route: gex:pca`, `normalize: pearson_residuals`, `hvg_flavor: pearson_residuals` | `hvg` → `pearson_residuals` → `pca` |
| `route: gex:pca`, `normalize: none`, `select: none` | `pca` |
| `route: atac:lsi`, `select_on: normalized` | `tfidf` → `accessible` → `lsi` |
| `route: atac:spectral`, `normalize: none` | `accessible` → `spectral` |
| `route: gex:pca`, `regress: total_counts` | `log1pnorm` → `hvg` → `regress` → `pca` |
| `route: gex:pca`, `scale: robust`, `scale_by: sample` | `log1pnorm` → `hvg` → `scale` → `pca` |
| `route: atac:lsi`, `integrate: harmony` | `accessible` → `tfidf` → `lsi` → `harmony` |

Without a normalisation, or with a dense one (`pearson_residuals`, `pflog`), `select_on` defaults to `counts`, and
`normalized` is refused; with `select: none` it is not read. The [Runs sheet](runs-sheet.md#steps) lists every rule.

## Steps

| Step | Kind | Reads | CPU | GPU | `auto` |
|---|---|---|---|---|---|
| `log1pnorm` | gex normalisation | `gex_counts_key`, `log1pnorm_target_sum` | scanpy | none | CPU |
| `pearson_residuals` | gex normalisation | `gex_counts_key`, `pearson_residuals_theta`, `pearson_residuals_clip` | scanpy's formula | none | CPU |
| `pflog` | gex normalisation | `gex_counts_key`, `pflog_alpha` | scanpy 1.13's formula | none | CPU |
| `hvg` | gex selection | `gex_counts_key`, `hvg_flavor`, `hvg_n_top_genes`, `hvg_batch_key` | scanpy | none | CPU |
| `pca` | gex embedding | `gex_counts_key`, `pca_n_comps`, `seed`, `pca_engine` | scanpy | rapids-singlecell | CPU |
| `tfidf` | atac normalisation | `atac_counts_key`, `tfidf_scale_factor` | NumPy | none | CPU |
| `accessible` | atac selection | `atac_counts_key`, `accessible_n_features`, `accessible_filter_lower_quantile`, `accessible_filter_upper_quantile` | snapATAC2 | none | CPU |
| `lsi` | atac embedding | `atac_counts_key`, `lsi_n_comps`, `lsi_drop_first`, `seed`, `lsi_engine` | SciPy's ARPACK | CuPy | GPU |
| `spectral` | atac embedding | `atac_counts_key`, `spectral_n_comps`, `spectral_weighted_by_sd`, `seed`, `spectral_engine` | snapATAC2 | a CuPy port of snapATAC2's algorithm | GPU |
| `scvi` | gex embedding | `gex_counts_key`, `scvi_batch_key`, `scvi_categorical_covariate_keys`, `scvi_continuous_covariate_keys`, `scvi_n_latent`, `scvi_n_hidden`, `scvi_n_layers`, `scvi_dropout_rate`, `scvi_gene_likelihood`, `scvi_max_epochs`, `scvi_batch_size`, `scvi_lr`, `seed`, `scvi_engine` | scvi-tools | scvi-tools | GPU |
| `scanvi` | gex embedding | `scanvi_label_key`, `scanvi_max_epochs`, `seed`, `scanvi_engine` (and its `scvi` step's) | scvi-tools | scvi-tools | GPU |
| `bivi` | gex embedding | `spliced_key`, `unspliced_key`, `bivi_mode`, `bivi_batch_key`, `bivi_n_latent`, `bivi_n_hidden`, `bivi_n_layers`, `bivi_dropout_rate`, `bivi_max_epochs`, `bivi_batch_size`, `bivi_lr`, `seed`, `bivi_engine` | biVI (on scvi-tools) | biVI | GPU |
| `resolvi` | gex embedding | `gex_counts_key`, `spatial_key`, `slice_key`, `resolvi_batch_key`, `resolvi_n_neighbors`, `resolvi_n_latent`, `resolvi_n_hidden`, `resolvi_n_layers`, `resolvi_dropout_rate`, `resolvi_dispersion`, `resolvi_gene_likelihood`, `resolvi_max_epochs`, `resolvi_batch_size`, `resolvi_lr`, `seed`, `resolvi_engine` | scvi-tools | scvi-tools | GPU |
| `scviva` | gex embedding | `spatial_key`, `slice_key`, `scviva_label_key`, `scviva_batch_key`, `scviva_k_nn`, `scviva_n_latent`, `scviva_n_hidden`, `scviva_n_layers`, `scviva_gene_likelihood`, `scviva_max_epochs`, `seed`, `scviva_engine` (and its `scvi` step's) | scvi-tools | scvi-tools | GPU |
| `banksy` | gex embedding | `gex_counts_key`, `spatial_key`, `slice_key`, `banksy_lambda`, `banksy_k_geom`, `banksy_max_m`, `banksy_n_comps`, `seed` | pybanksy | none | CPU |
| `peakvi` | atac embedding | `atac_counts_key`, `peakvi_batch_key`, `peakvi_n_hidden`, `peakvi_n_latent`, `peakvi_max_epochs`, `seed`, `peakvi_engine` | scvi-tools | scvi-tools | GPU |
| `regress` | gex residual regression | `gex_counts_key`, `regress`, `regress_engine` | scanpy | rapids-singlecell | CPU |
| `scale` | gex scaling | `gex_counts_key`, `scale`, `scale_by`, `scale_max_value` | scanpy, NumPy (`robust`) | none | CPU |
| `harmony` | batch integration (both) | `harmony_batch_key`, `harmony_theta`, `harmony_max_iter`, `seed`, `harmony_engine` | harmonypy | rapids-singlecell | CPU |
| `wnn` | multiome embedding | `gex_run`, `atac_run`, `wnn_n_comps`, `seed` (and `neighbors_n_neighbors`) | muon | none | CPU |
| `mofa` | multiome embedding | `gex_run`, `atac_run`, `mofa_n_factors`, `seed` | mofapy2 | none | CPU |
| `multispectral` | multiome embedding | `gex_run`, `atac_run`, `gex_counts_key`, `atac_counts_key`, `multispectral_n_comps`, `multispectral_weighted_by_sd`, `seed` | snapATAC2 | none | CPU |
| `multivi` | multiome embedding | `gex_run`, `atac_run`, `gex_counts_key`, `atac_counts_key`, `multivi_batch_key`, `multivi_n_hidden`, `multivi_n_latent`, `multivi_max_epochs`, `seed`, `multivi_engine` | scvi-tools | scvi-tools | GPU |

An embedding reads its modality's counts key too: it reads the counts object when no step before it normalises. A
run reads the parameters of its steps; those are the keys its runs-sheet entry may set
([Runs sheet](runs-sheet.md#keys)), except `spatial_key`, `slice_key`, `spliced_key` and `unspliced_key`, which are
pipeline parameters only. Engines are parameters too, resolved to `cpu` or `gpu` before tasks are named, so a CPU run
and a GPU run never share a task.

## After every run

These run on every distinct embedding task, not per route, and are shared by the runs that end in the same task.
The kNN graph is computed whatever the flags (a `multiome:wnn` run's is WNN's own graph); the UMAP is drawn from it,
and the t-SNE from the embedding itself.

| Step | Reads | CPU | GPU | `auto` |
|---|---|---|---|---|
| `neighbors` | `neighbors_n_neighbors`, `neighbors_engine` | scanpy, with scikit-learn's exact search | rapids-singlecell, exact (`brute`) | GPU |
| `umap` (`--lowdim`) | the graph, `umap_min_dist`, `seed`, `umap_engine` | scanpy | rapids-singlecell | GPU |
| `tsne` (`--lowdim`) | the embedding, `tsne_perplexity`, `seed`, `tsne_engine` | openTSNE | cuML | GPU |
| `plots` (`--lowdim`) | `plot_color_by`, `plot_dpi`, `label_key`, `batch_key`, `gex_counts_key` (for genes), `spatial_key` and `slice_key` (figures on the coordinates) | scanpy | none | CPU |
| `scib` (`--scib`) | `scib_fraction`, `seed`, `label_key`, `batch_key`, `scib_engine` | scib-metrics (jax) | scib-metrics (jax) | GPU |
| kNN agreement (`--scib`) | the graphs of a folder's runs | anndata, SciPy | none | CPU |

## Processes

Each step runs as a Nextflow process, and a step with a GPU path has a process for each engine. These are the names in
the log, in error messages and in `software_versions.yml`, and the names a `withName` selector in a config file
matches ([Troubleshooting](../troubleshooting.md#memory-and-time)).

| Step | CPU | GPU |
|---|---|---|
| `log1pnorm` | `SCANPY_LOG1PNORM` | |
| `pearson_residuals` | `SCANPY_PEARSONRESIDUALS` | |
| `pflog` | `SCANPY_PFLOG` | |
| `hvg` | `SCANPY_HVG_BEFORE` (on the counts), `SCANPY_HVG_AFTER` (on normalised values) | |
| `pca` | `SCANPY_PCA` | `RAPIDSSINGLECELL_PCA` |
| `tfidf` | `ATAC_TFIDF` | |
| `accessible` | `SNAPATAC2_SELECTFEATURES_BEFORE`, `SNAPATAC2_SELECTFEATURES_AFTER` | |
| `lsi` | `ATAC_LSI` | `CUPY_LSI` |
| `spectral` | `SNAPATAC2_SPECTRAL` | `CUPY_SPECTRAL` |
| `scvi` | `SCVITOOLS_SCVI` | `SCVITOOLS_SCVI` (one image runs on both) |
| `scanvi` | `SCVITOOLS_SCANVI` | `SCVITOOLS_SCANVI` |
| `peakvi` | `SCVITOOLS_PEAKVI` | `SCVITOOLS_PEAKVI` |
| `bivi` | `BIVI` | `BIVI` |
| `resolvi` | `SCVITOOLS_RESOLVI` | `SCVITOOLS_RESOLVI` |
| `scviva` | `SCVITOOLS_SCVIVA` | `SCVITOOLS_SCVIVA` |
| `banksy` | `PYBANKSY_BANKSY` | |
| `regress` | `SCANPY_REGRESSOUT` | `RAPIDSSINGLECELL_REGRESSOUT` |
| `scale` | `SCANPY_SCALE` | |
| `harmony` | `HARMONYPY_HARMONY` | `RAPIDSSINGLECELL_HARMONY` |
| `wnn` | `MUON_WNN` | |
| `mofa` | `MOFAPY2_MOFA` | |
| `multispectral` | `SNAPATAC2_MULTISPECTRAL` | |
| `multivi` | `SCVITOOLS_MULTIVI` | `SCVITOOLS_MULTIVI` |
| `neighbors` | `SCANPY_NEIGHBORS` | `RAPIDSSINGLECELL_NEIGHBORS` |
| `umap` | `SCANPY_UMAP` | `RAPIDSSINGLECELL_UMAP` |
| `tsne` | `OPENTSNE_TSNE` | `CUML_TSNE` |
| `plots` | `SCANPY_PLOTEMBEDDING` | |
| `scib` | `SCIBMETRICS_BENCHMARK` | `SCIBMETRICS_BENCHMARK` (one image runs on both) |
| kNN agreement (`--scib`) | `ANNDATA_KNNAGREEMENT` | |
| report (`--report`) | `REPORT_HTML` | |

## Ids

| Item | Id | Example |
|---|---|---|
| dataset | `<name>.<modality>`; a part of a split dataset `<name>.<value>.<modality>` | `atlas.gex`, `pbmc.D1.gex` |
| run | `<dataset>.<run>`; a multiome run's dataset is its shared folder's gex dataset | `atlas.gex.pca_grid-03`, `atlas.shared.gex.wnn` |
| task | `<dataset>.<step>`, with `-NN` when the runs give that step several distinct parameter sets | `atlas.gex.hvg-02` |
| graph, UMAP or t-SNE task | its embedding task, then `.neighbors`, `.umap` or `.tsne` | `atlas.gex.pca-02.neighbors` |

A step's parameter set includes the steps before it, in order, and their parameters: an `hvg` on the counts and an
`hvg` on the normalised values are different tasks. Its sets are numbered in the order the runs sheet first gives
them, across every run, so a task keeps its number on every dataset. The log lists every run and its
tasks before any work starts.

## scib's baselines

With `--scib`, each modality with a route gets a hidden baseline, scib-metrics' unintegrated reference for PCR
comparison:

| Modality | Baseline | Route |
|---|---|---|
| gex | `pca_baseline` | `gex:pca` with the pipeline's parameters |
| atac | `lsi_baseline` | `atac:lsi` with the pipeline's parameters |

A baseline is computed only for datasets with two or more batches, and is not a run: it has no figures and no row in
the tables. A run with the same parameters shares its tasks. The two names are reserved in both sheets.
