---
title: Parameters
parent: Reference
nav_order: 1
---

# Parameters
{: .no_toc }

Every parameter, grouped as `--help` groups them. Give them on the command line (`--pca_n_comps 30`) or in a
params file (`-params-file params.yml`). `nextflow run cellgeni/nf-sc-embedding --help <parameter>` prints one
parameter's help, and `--helpFull` every parameter's.

Parameters marked **per run** can also be set in a runs-sheet entry, where a list is a grid axis
([Runs sheet](runs-sheet.md)). An entry that leaves one out takes the value given here.

1. TOC
{:toc}

## Input and output

| Parameter | Default | |
|---|---|---|
| `--input` | | The samplesheet (CSV, TSV, YAML or JSON; [Samplesheet](samplesheet.md)). Needs `--runs`. |
| `--embeddings` | | The embeddings sheet, in place of `--input` and `--runs` ([Embeddings sheet](embeddings-sheet.md)). Giving both inputs, or neither, stops the run at launch. |
| `--outdir` | `results` | The output folder ([Outputs](outputs.md)). |
| `--publish_mode` | `copy` | How outputs get there: `copy`, `copyNoFollow`, `link`, `move`, `rellink` or `symlink`. |
| `--barcode_column` | `obs_names` | The obs column matched to the metadata CSV's `barcode` column; `obs_names` is the obs index. |
| `--barcode_delimiter` | | Renames every cell to `<barcode><delimiter><sample id>` at ingest, so samples that share barcodes can be pooled. |
| `--original_names_key` | `original_obs_names` | The obs column that keeps each cell's original name when `--barcode_delimiter` renames it. Metadata barcodes are matched to it. |
| `--concat_join` | `outer` | Features of a pooled dataset: the union of its samples' (`outer`) or those they share (`inner`). |
| `--gex_counts_key` | `X` | **Per run.** Where the RNA counts are: `X`, `layers/<name>` or `raw/X`. They must be whole numbers. |
| `--atac_counts_key` | `X` | **Per run.** Where the ATAC counts are: `X`, `layers/<name>` or `raw/X`. |
| `--batch_key` | `sample` | The obs column holding the batch, for figures and scib. Pooling fills it with the samplesheet ids, unless every pooled object has it already. |
| `--label_key` | `celltype` | The obs column holding cell labels, for figures and scib's bio-conservation metrics. |
| `--multiome_mode` | `shared` | Datasets and samples whose rows give both modalities: embed gex and atac on the cells they share, side by side in the dataset's folder (`shared`), each on its own cells in `<folder>/gex` and `<folder>/atac` (`independent`), or both (`all`). `shared` needs every sample of such a dataset to give both; `all` leaves the others out of the shared cells, with a warning. A dataset with one modality runs on its own cells, whatever the mode ([Datasets](../guides/datasets.md#multiome-datasets)). Not read with `--embeddings`. |
| `--spatial_key` | `spatial` | The obsm key of the cells' coordinates (x and y first). The spatial routes read them, and the figures show the cells at them; a dataset that a spatial run applies to must have them, or the launch stops ([Spatial embedding](../methods/spatial/index.md)). |
| `--spliced_key` | `layers/spliced` | Where each gene's spliced counts are: `X` or `layers/<name>`; several joined by commas are summed. `gex:bivi` reads them, and a dataset it applies to without them stops the launch ([biVI](../methods/embedding/bivi.md)). |
| `--unspliced_key` | `layers/unspliced` | The same for the unspliced counts, such as `layers/unspliced,layers/ambiguous` (Velocyto's ambiguous reads counted as unspliced). |
| `--slice_key` | `sample` | The obs column naming each cell's tissue section: spatial neighbours are found within a section, and the figures on the coordinates have a panel per section. Pooling fills it with the samplesheet ids, as for `--batch_key`; a dataset without it is one section. |

## Runs

| Parameter | Default | |
|---|---|---|
| `--runs` | | The runs sheet (YAML or JSON; [Runs sheet](runs-sheet.md)). Needed with `--input`. |

## Compute engine

Each takes `cpu`, `gpu` or `auto`. A per-step engine overrides `--engine`, and a runs-sheet entry overrides both
([GPU, engines and queues](../guides/engines.md)).

| Parameter | Default | |
|---|---|---|
| `--engine` | `auto` | Every GPU-capable step. `auto` puts `lsi`, `spectral`, the generative models, `neighbors`, `umap`, `tsne` and `scib` on the GPU, `pca` on the CPU. Normalisation and feature selection always run on the CPU. |
| `--pca_engine` | `--engine` | **Per run.** PCA. |
| `--lsi_engine` | `--engine` | **Per run.** LSI. |
| `--spectral_engine` | `--engine` | **Per run.** The ATAC spectral embedding. |
| `--regress_engine` | `--engine` | **Per run.** The residual regression (`auto`: CPU). |
| `--harmony_engine` | `--engine` | **Per run.** Harmony (`auto`: CPU). |
| `--scvi_engine` | `--engine` | **Per run.** scVI (`gex:scvi`, and `gex:scanvi`'s scVI model; `auto`: GPU). |
| `--scanvi_engine` | `--engine` | **Per run.** scANVI (`auto`: GPU). |
| `--peakvi_engine` | `--engine` | **Per run.** PeakVI (`auto`: GPU). |
| `--multivi_engine` | `--engine` | **Per run.** MultiVI (`auto`: GPU). |
| `--bivi_engine` | `--engine` | **Per run.** biVI (`auto`: GPU). |
| `--resolvi_engine` | `--engine` | **Per run.** ResolVI (`auto`: GPU). |
| `--scviva_engine` | `--engine` | **Per run.** scVIVA (`auto`: GPU). |
| `--neighbors_engine` | `--engine` | kNN graphs. |
| `--umap_engine` | `--engine` | UMAPs. |
| `--tsne_engine` | `--engine` | t-SNEs. |
| `--scib_engine` | `--engine` | scib-metrics. |

## gex: normalisation, highly variable genes, PCA

Which of these steps a run has, and in what order, is the runs sheet's `normalize`, `select` and `select_on`
([Runs sheet](runs-sheet.md#steps)); they have no pipeline parameter.

| Parameter | Default | |
|---|---|---|
| `--log1pnorm_target_sum` | `10000` | **Per run.** Total counts per cell after normalisation (`log1pnorm`). |
| `--pearson_residuals_theta` | `100` | **Per run.** Overdispersion θ of the negative binomial behind the analytic Pearson residuals (`pearson_residuals`), shared by every gene. |
| `--pearson_residuals_clip` | | **Per run.** Pearson residuals are clipped to [−clip, clip]; unset, clip is the square root of the number of cells. |
| `--pflog_alpha` | | **Per run.** Overdispersion α of PFlog's log1p(4αx) (`pflog`); unset, it is estimated from the counts, over every gene. |
| `--hvg_flavor` | `seurat` | **Per run.** Highly variable gene flavour: `seurat` and `cell_ranger` select on log-normalised values, `seurat_v3`, `seurat_v3_paper` and `pearson_residuals` on counts (the only ones `select_on: counts`, and so `pearson_residuals` and `pflog`, take). |
| `--hvg_n_top_genes` | `5000` | **Per run.** Number of highly variable genes (at least 2). |
| `--hvg_batch_key` | | **Per run.** An obs column: select genes within each batch, then merge. |
| `--scale_by` | | **Per run.** An obs column whose groups the scale step (runs-sheet `scale`) scales separately, such as the sample; unset, it scales across all cells. |
| `--scale_max_value` | `10` | **Per run.** The scale step clips the scaled values to [−`scale_max_value`, `scale_max_value`]. |
| `--pca_n_comps` | `50` | **Per run.** Principal components (at least 1; capped by the data). |

[log1p(total)](../methods/normalisation/log1p.md), [Highly variable genes](../methods/selection/hvg.md),
[Scaling](../methods/batch-correction/scaling.md) and [PCA](../methods/embedding/pca.md) explain them.

## ATAC: feature selection, TF-IDF, LSI, spectral embedding

| Parameter | Default | |
|---|---|---|
| `--accessible_n_features` | `100000` | **Per run.** Features the `accessible` selection keeps: the most accessible, after the quantile filters (at least 2). |
| `--accessible_filter_lower_quantile` | `0.005` | **Per run.** Fraction of least accessible features left out. |
| `--accessible_filter_upper_quantile` | `0.005` | **Per run.** Fraction of most accessible features left out. |
| `--tfidf_scale_factor` | `10000` | **Per run.** Scale factor of the TF-IDF's term frequency, before the log. |
| `--lsi_n_comps` | `50` | **Per run.** LSI components (at least 1). |
| `--lsi_drop_first` | `false` | **Per run.** Drop the first LSI component, which mostly follows sequencing depth. |
| `--spectral_n_comps` | `50` | **Per run.** Spectral components (at least 1). |
| `--spectral_weighted_by_sd` | `true` | **Per run.** Keep positive eigenvalues only, and scale each eigenvector by its eigenvalue's square root. |
| `--seed` | `4` | **Per run.** Random seed of PCA, LSI, the spectral embeddings, the generative models, MOFA+, UMAP, t-SNE and scib's subsample. |

[Accessible features](../methods/selection/accessible.md), [TF-IDF](../methods/normalisation/tfidf.md),
[LSI](../methods/embedding/lsi.md) and [Spectral](../methods/embedding/spectral.md)
explain them.

## Batch integration

Whether a run regresses covariates out or integrates batches is the runs sheet's `regress` and `integrate`
([Runs sheet](runs-sheet.md#steps)); they have no pipeline parameter.

| Parameter | Default | |
|---|---|---|
| `--harmony_batch_key` | `--batch_key` | **Per run.** The obs column Harmony corrects for. Every cell needs a value, and the column two or more values. |
| `--harmony_theta` | `2.0` | **Per run.** Harmony's diversity penalty: higher mixes batches harder (at least 0). |
| `--harmony_max_iter` | `10` | **Per run.** Harmony's rounds of clustering and correction (at least 1). |

[Harmony](../methods/batch-correction/harmony.md) and [Residual regression](../methods/batch-correction/residuals.md)
explain them.

## Multiome integration

The runs sheet's multiome routes embed a multiome dataset's two modalities together, on its shared cells, from the
gex and atac runs its entry names (`gex_run`, `atac_run`: runs-sheet keys, with no pipeline parameter;
[Runs sheet](runs-sheet.md#multiome-routes)). They run on the CPU.

| Parameter | Default | |
|---|---|---|
| `--wnn_n_comps` | `30` | **Per run.** Dimensions of the WNN graph's spectral embedding (`multiome:wnn`). WNN's neighbours per cell are `--neighbors_n_neighbors`, and its graph is the run's kNN graph. |
| `--mofa_n_factors` | `10` | **Per run.** MOFA+'s factors (`multiome:mofa`). MOFA+ holds both matrices dense, with copies: about cells × (genes + peaks) × 17 bytes. |
| `--multispectral_n_comps` | `30` | **Per run.** Eigenvectors of the joint spectral embedding (`multiome:spectral`). |
| `--multispectral_weighted_by_sd` | `true` | **Per run.** Keep the joint spectral embedding's positive eigenvalues only, and scale each eigenvector by its square root. |

[Modality integration](../methods/multiome/index.md) explains the three methods.

## Generative models

scvi-tools models of the counts ([Routes and steps](routes.md#routes)): scVI and scANVI (`gex:scvi`, `gex:scanvi`),
biVI (`gex:bivi`, of each gene's unspliced and spliced counts), PeakVI (`atac:peakvi`) and MultiVI
(`multiome:multivi`). Each reads the counts in its run's features, trains on the
GPU by default, and publishes its model ([Outputs](outputs.md#models)). A batch key of `none` models no batch, and a
dataset without the column is one batch (a single sample has no `sample` column).

| Parameter | Default | |
|---|---|---|
| `--scvi_batch_key` | `--batch_key` | **Per run.** The obs column scVI models as the batch. |
| `--scvi_categorical_covariate_keys` | | **Per run.** Further categorical obs columns scVI models, joined by commas. |
| `--scvi_continuous_covariate_keys` | | **Per run.** Continuous obs columns scVI models, joined by commas (`pct_counts_mt`). |
| `--scvi_n_latent` | `10` | **Per run.** Latent dimensions: the embedding's (`gex:scvi`, `gex:scanvi`). |
| `--scvi_n_hidden` | `128` | **Per run.** Hidden units per layer of the encoder and decoder. |
| `--scvi_n_layers` | `1` | **Per run.** Hidden layers of the encoder and decoder. |
| `--scvi_dropout_rate` | `0.1` | **Per run.** Dropout rate of the networks. |
| `--scvi_gene_likelihood` | `zinb` | **Per run.** The count distribution: `zinb` (zero-inflated negative binomial), `nb` or `poisson`. |
| `--scvi_max_epochs` | | **Per run.** Training epochs. Default: scvi-tools' heuristic, 400 up to 20,000 cells, then 400 × 20,000 / cells. |
| `--scvi_batch_size` | `128` | **Per run.** Cells per minibatch. |
| `--scvi_lr` | `0.001` | **Per run.** The learning rate (Adam). |
| `--scanvi_label_key` | `--label_key` | **Per run.** The obs column of the labels scANVI trains with; cells without one are kept, unlabelled. |
| `--scanvi_max_epochs` | | **Per run.** scANVI's epochs after its scVI model. Default: scvi-tools', a third of scVI's heuristic, from 2 to 10. |
| `--bivi_mode` | `bursty` | **Per run.** biVI's model of transcription: `bursty`, `extrinsic` (a constant rate that varies between cells) or `constitutive` (a constant rate). |
| `--bivi_batch_key` | `--batch_key` | **Per run.** The obs column biVI models as the batch. |
| `--bivi_n_latent` | `10` | **Per run.** biVI's latent dimensions: the embedding's. |
| `--bivi_n_hidden` | `128` | **Per run.** Hidden units per layer of biVI's encoder and decoder. |
| `--bivi_n_layers` | `3` | **Per run.** Hidden layers of biVI's encoder and decoder. |
| `--bivi_dropout_rate` | `0.1` | **Per run.** Dropout rate of biVI's networks. |
| `--bivi_max_epochs` | | **Per run.** biVI's training epochs. Default: scvi-tools' heuristic, as scVI's; the KL term warms up over the first half. |
| `--bivi_batch_size` | `128` | **Per run.** Cells per biVI minibatch. |
| `--bivi_lr` | `0.001` | **Per run.** biVI's learning rate (Adam). |
| `--peakvi_batch_key` | `--batch_key` | **Per run.** The obs column PeakVI models as the batch. |
| `--peakvi_n_hidden` | | **Per run.** Hidden units of PeakVI's networks. Default: the square root of the peaks. |
| `--peakvi_n_latent` | | **Per run.** Latent dimensions. Default: the square root of the hidden units. |
| `--peakvi_max_epochs` | `500` | **Per run.** Most training epochs: training stops earlier when the validation loss stops improving. |
| `--multivi_batch_key` | `--batch_key` | **Per run.** The obs column MultiVI models as the batch, from the gex object. |
| `--multivi_n_hidden` | | **Per run.** Hidden units. Default: the square root of the peaks. |
| `--multivi_n_latent` | | **Per run.** Latent dimensions. Default: the square root of the hidden units. |
| `--multivi_max_epochs` | `500` | **Per run.** Most training epochs, with early stopping as PeakVI's. |

[scVI](../methods/embedding/scvi.md), [scANVI](../methods/embedding/scanvi.md), [biVI](../methods/embedding/bivi.md),
[PeakVI](../methods/embedding/peakvi.md) and [MultiVI](../methods/multiome/multivi.md) explain them.

## Spatial embeddings

Embeddings that read the cells' coordinates (`--spatial_key`) within each section (`--slice_key`): ResolVI and scVIVA
(`gex:resolvi`, `gex:scviva`; scvi-tools, on the GPU by default, their models published) and BANKSY (`gex:banksy`).
They read every gene by default. A batch key of `none` models no batch, and a dataset without the column is one batch.

| Parameter | Default | |
|---|---|---|
| `--resolvi_batch_key` | `--batch_key` | **Per run.** The obs column ResolVI models as the batch. |
| `--resolvi_n_neighbors` | `10` | **Per run.** Spatial neighbours per cell from which ResolVI models counts diffusing into it. |
| `--resolvi_n_latent` | `10` | **Per run.** Latent dimensions: the embedding's. |
| `--resolvi_n_hidden` | `32` | **Per run.** Hidden units per layer, except the encoder's (128). |
| `--resolvi_n_layers` | `2` | **Per run.** Hidden layers. |
| `--resolvi_dropout_rate` | `0.05` | **Per run.** Dropout rate of the networks. |
| `--resolvi_dispersion` | `gene` | **Per run.** The negative binomial's dispersion: per gene (`gene`) or per gene and batch (`gene-batch`). |
| `--resolvi_gene_likelihood` | `nb` | **Per run.** The count distribution: `nb` or `poisson`. |
| `--resolvi_max_epochs` | `50` | **Per run.** Training epochs, all of them run. |
| `--resolvi_batch_size` | `512` | **Per run.** Cells per minibatch. |
| `--resolvi_lr` | `0.003` | **Per run.** The learning rate. |
| `--scviva_label_key` | `--label_key` | **Per run.** The obs column of the cell types whose mix in each niche scVIVA models; cells without one form one more type, `unlabelled`. |
| `--scviva_batch_key` | `--batch_key` | **Per run.** The obs column scVIVA models as the batch. |
| `--scviva_k_nn` | `20` | **Per run.** Spatial neighbours that make each cell's niche. |
| `--scviva_n_latent` | `10` | **Per run.** Latent dimensions: the embedding's. |
| `--scviva_n_hidden` | `128` | **Per run.** Hidden units per layer. |
| `--scviva_n_layers` | `1` | **Per run.** Hidden layers. |
| `--scviva_gene_likelihood` | `poisson` | **Per run.** The count distribution: `zinb`, `nb` or `poisson`. |
| `--scviva_max_epochs` | | **Per run.** Training epochs. Default: scvi-tools' heuristic, as scVI's. |
| `--banksy_lambda` | `0.2` | **Per run.** The neighbourhood's weight, from 0 to 1: 0.2 for cell types, 0.8 for tissue domains. |
| `--banksy_k_geom` | `15` | **Per run.** Spatial neighbours of the neighbourhood mean (twice as many for the gradient). |
| `--banksy_max_m` | `1` | **Per run.** The azimuthal Gabor filter's highest order: 0, the neighbourhood mean only; 1, its gradient too. |
| `--banksy_n_comps` | `20` | **Per run.** Principal components of the BANKSY matrix: the embedding's dimensions. |

[ResolVI](../methods/spatial/resolvi.md), [scVIVA](../methods/spatial/scviva.md) and
[BANKSY](../methods/spatial/banksy.md) explain them; a `gex:scviva` run's scVI step reads the `scvi_*` parameters.

## kNN graph

Every embedding task gets an exact kNN graph, whatever `--lowdim` says: the UMAPs are drawn from it, and it is
published for clustering ([Outputs](outputs.md#knn-graphs)).

| Parameter | Default | |
|---|---|---|
| `--neighbors_n_neighbors` | `15` | Neighbours of each cell, counting the cell itself (at least 2). Distances are Euclidean. |

## UMAPs, t-SNEs and figures

| Parameter | Default | |
|---|---|---|
| `--lowdim` | `umap,tsne` | The low-dimensional visualisations of every run, with their figures: `umap`, `tsne`, both (comma-separated) or `none`. Each is computed once per embedding task, published in `lowdim/` and drawn in `plots/<method>/` ([Figures](../guides/figures.md)). The figures on the cells' coordinates come with the first one. `none` computes neither and draws no figure. |
| `--plot_color_by` | | Comma-separated obs columns and genes to colour cells by. Replaces the default colours: the batch column (for a dataset with two or more batches) and `--label_key`. |
| `--plot_dpi` | `150` | Resolution of the PNG figures (at least 50). |
| `--umap_min_dist` | `0.5` | UMAP's `min_dist`. |
| `--tsne_perplexity` | `30` | t-SNE's perplexity, on 3 × perplexity neighbours per cell (at most 341: cuML takes at most 1,023 neighbours). A dataset of 3 × perplexity cells or fewer gets the largest it allows, (n − 1) / 3. |

## scib-metrics

| Parameter | Default | |
|---|---|---|
| `--scib` | `false` | Score every run of each dataset with two or more batches or with cell labels, and compare the kNN graphs of each folder's runs ([Scoring with scib](../guides/scib.md)). |
| `--scib_fraction` | `1.0` | Fraction of cells to score: a stratified, seeded subsample, the same cells for every run of a dataset. |

## Outputs

| Parameter | Default | |
|---|---|---|
| `--assemble` | `false` | Also write each dataset's counts object with every embedding, UMAP and t-SNE in obsm. The slim object, without counts, is always written. |
| `--report` | `true` | Write `report.html`: one page with every folder's figures, scores and kNN agreement, and the runs table ([Outputs](outputs.md#the-report)). |

## Sanger farm

Read only with `-profile sanger`.

| Parameter | Default | |
|---|---|---|
| `--gpu_queue` | `gpu` | LSF queue of GPU tasks: `gpu`, `tiger22-inference` or `cub22-inference`. |
| `--gpu_gmem` | `40000` | GPU memory (MB) asked for per GPU task, 8000 more on each retry. 40000 or more keeps RAPIDS jobs off V100s. The scvi-tools models (`scvi`, `scanvi`, `peakvi`, `multivi`, `resolvi`, `scviva`) ask for 10000 instead, which V100s can take. |
| `--costcode` | | LSF cost code (`-G`): `s4690` for `tiger22-inference` and `cub22-inference`. |

## Help

| Parameter | |
|---|---|
| `--help` | The help, grouped as above. With a parameter name, that parameter's help. |
| `--helpFull` | The help of every parameter. |

## Nextflow options

These take one dash.

| Option | |
|---|---|
| `-profile` | Comma-separated: a container engine (`singularity`, `apptainer`, `docker`), `sanger` (LSF and Singularity on the Sanger farm), `local`, or a test profile: `test`, `test_atac`, `test_paired`, `test_10x`, `test_split`, `test_grid`, `test_scib`, `test_embeddings`, `test_steps`, `test_integrate`, `test_multiome`, `test_models`, `test_spatial`. |
| `-resume` | Reuse the tasks of the last run that have not changed ([Reruns and `-resume`](../guides/reruns.md)). |
| `-c <file>` | A config file: resources, `ext.args` for a step, executor settings. |
| `-params-file <file>` | Parameters as YAML or JSON. |
| `-with-report`, `-with-timeline`, `-with-trace` | Nextflow's run reports; none is written by default. |
| `-stub-run` | Run every task as a stub: checks the wiring without computing anything. |

## Tool arguments

The pipeline builds each step's arguments from the parameters above. To pass an option it does not expose, set the
process's `ext.args` in a config file (`-c my.config`). It replaces the pipeline's arguments for that step, so
repeat the ones you want to keep:

```groovy
process {
    withName: '.*:SCANPY_PLOTEMBEDDING' {
        ext.args = "--color 'celltype,sample' --dpi 300 --point-size 4"
    }
}
```

Each module's options are in its script's `--help` and its `README.md` under `modules/cellgeni/`. `ext.prefix`
likewise replaces a step's output names.
