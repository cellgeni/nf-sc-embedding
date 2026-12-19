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

## Runs

| Parameter | Default | |
|---|---|---|
| `--runs` | | The runs sheet (YAML or JSON; [Runs sheet](runs-sheet.md)). Needed with `--input`. |

## Compute engine

Each takes `cpu`, `gpu` or `auto`. A per-step engine overrides `--engine`, and a runs-sheet entry overrides both
([GPU, engines and queues](../guides/engines.md)).

| Parameter | Default | |
|---|---|---|
| `--engine` | `auto` | Every GPU-capable step. `auto` puts `lsi`, `spectral`, `neighbors`, `umap` and `scib` on the GPU, `pca` on the CPU. Normalisation and feature selection always run on the CPU. |
| `--pca_engine` | `--engine` | **Per run.** PCA. |
| `--lsi_engine` | `--engine` | **Per run.** LSI. |
| `--spectral_engine` | `--engine` | **Per run.** The ATAC spectral embedding. |
| `--regress_engine` | `--engine` | **Per run.** The residual regression (`auto`: CPU). |
| `--harmony_engine` | `--engine` | **Per run.** Harmony (`auto`: CPU). |
| `--neighbors_engine` | `--engine` | kNN graphs. |
| `--umap_engine` | `--engine` | UMAPs. |
| `--scib_engine` | `--engine` | scib-metrics. |

## gex: normalisation, highly variable genes, PCA

Which of these steps a run has, and in what order, is the runs sheet's `normalize`, `select` and `select_on`
([Runs sheet](runs-sheet.md#steps)); they have no pipeline parameter.

| Parameter | Default | |
|---|---|---|
| `--log1pnorm_target_sum` | `10000` | **Per run.** Total counts per cell after normalisation (`log1pnorm`). |
| `--hvg_flavor` | `seurat` | **Per run.** Highly variable gene flavour: `seurat` and `cell_ranger` select on log-normalised values, `seurat_v3` and `seurat_v3_paper` on counts (the only ones `select_on: counts` takes). |
| `--hvg_n_top_genes` | `5000` | **Per run.** Number of highly variable genes (at least 2). |
| `--hvg_batch_key` | | **Per run.** An obs column: select genes within each batch, then merge. |
| `--pca_n_comps` | `50` | **Per run.** Principal components (at least 1; capped by the data). |
| `--pca_scale` | `false` | **Per run.** Scale genes to unit variance, clipped at 10, before PCA. |

[log1p(total)](../methods/normalisation/log1p.md), [Highly variable genes](../methods/selection/hvg.md) and
[PCA](../methods/embedding/pca.md) explain them.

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
| `--seed` | `4` | **Per run.** Random seed of PCA, LSI, the spectral embedding, UMAP and scib's subsample. |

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

## kNN graph

Every embedding task gets an exact kNN graph, with or without `--umap`: the UMAPs are drawn from it, and it is
published for clustering ([Outputs](outputs.md#knn-graphs)).

| Parameter | Default | |
|---|---|---|
| `--neighbors_n_neighbors` | `15` | Neighbours of each cell, counting the cell itself (at least 2). Distances are Euclidean. |

## UMAPs and figures

| Parameter | Default | |
|---|---|---|
| `--umap` | `true` | Compute a UMAP of every run and draw its figures. `--umap false` writes no UMAP, figure or `umap/` folder. |
| `--plot_color_by` | | Comma-separated obs columns and genes to colour cells by. Replaces the default colours: the batch column (for a dataset with two or more batches) and `--label_key`. |
| `--plot_dpi` | `150` | Resolution of the PNG figures (at least 50). |
| `--umap_min_dist` | `0.5` | UMAP's `min_dist`. |

## scib-metrics

| Parameter | Default | |
|---|---|---|
| `--scib` | `false` | Score every run of each dataset with two or more batches or with cell labels, and compare the kNN graphs of each folder's runs ([Scoring with scib](../guides/scib.md)). |
| `--scib_fraction` | `1.0` | Fraction of cells to score: a stratified, seeded subsample, the same cells for every run of a dataset. |

## Outputs

| Parameter | Default | |
|---|---|---|
| `--assemble` | `false` | Also write each dataset's counts object with every embedding and UMAP in obsm. The slim object, without counts, is always written. |
| `--report` | `true` | Write `report.html`: one page with every folder's figures, scores and kNN agreement, and the runs table ([Outputs](outputs.md#the-report)). |

## Sanger farm

Read only with `-profile sanger`.

| Parameter | Default | |
|---|---|---|
| `--gpu_queue` | `gpu` | LSF queue of GPU tasks: `gpu`, `tiger22-inference` or `cub22-inference`. |
| `--gpu_gmem` | `40000` | GPU memory (MB) asked for per GPU task, 8000 more on each retry. 40000 or more keeps RAPIDS jobs off V100s. |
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
| `-profile` | Comma-separated: a container engine (`singularity`, `apptainer`, `docker`), `sanger` (LSF and Singularity on the Sanger farm), `local`, or a test profile: `test`, `test_atac`, `test_paired`, `test_10x`, `test_split`, `test_grid`, `test_scib`, `test_embeddings`, `test_steps`. |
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
