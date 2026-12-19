---
title: Troubleshooting
nav_order: 11
---

# Troubleshooting
{: .no_toc }

What an error means and what to change. Messages are quoted as the pipeline prints them.

1. TOC
{:toc}

## Reading an error

- **Before any task runs,** the sheets are checked and every problem is listed at once
  ([Getting started](getting-started.md#when-the-pipeline-refuses-the-sheets)). Fix them all and launch again.
- **When a task fails,** Nextflow prints its process name, its command, its exit status, the end of its error output
  and its work folder (`nf-work/ab/cdef…`). That folder holds the script (`.command.sh`), its full log
  (`.command.log`) and error output (`.command.err`). The pipeline waits for the tasks already submitted, then stops.
- **After fixing,** launch the same command with `-resume`: finished tasks are reused
  ([Reruns and `-resume`](guides/reruns.md)).

## Memory and time

Tasks killed by the scheduler for memory (exit status 130–139 or 104) are retried up to three times with more
memory; a run-time-limit kill (LSF exit 140) is retried too, on a longer queue with `-profile sanger`. Steps that load
a count matrix ask for 8 GB plus an amount per stored value, so their request follows the data
([Large data](guides/large-data.md)).

If a step still runs out, raise its request in a config file and pass it with `-c`:

```groovy
process {
    withName: '.*:ATAC_LSI|.*:CUPY_LSI' {
        memory = { 200.GB * task.attempt }
    }
}
```

The process names are in the error message and in `software_versions.yml`. A step that runs on both engines has a
process for each (`ATAC_LSI` on CPU, `CUPY_LSI` on GPU): [Routes and steps](reference/routes.md#processes) lists
them. Requests are capped at 512 GB, 32 CPUs
and 168 hours (`resourceLimits` in `conf/base.config`).

## Inputs

| Message | What to do |
|---|---|
| `no element layers/counts in the input` | `--gex_counts_key` or `--atac_counts_key` names a matrix the object does not have. Give the one that holds the counts |
| `the counts are not whole numbers: point --counts-key at raw counts` | The RNA matrix holds normalised values. Point `--gex_counts_key` at the raw counts (`layers/counts`, `raw/X`) |
| A pooled dataset fails to concatenate on duplicate cell names | Samples share barcodes. Give `--barcode_delimiter _` to rename cells `<barcode>_<id>` |
| `obs['sample'] is in 2 of 3 inputs (...): drop it from them, or pool them under another batch key` | Some pooled objects have the `--batch_key` column and others do not. Add it to all of them, or to none (pooling then fills it with the samplesheet ids) |
| A dataset has far fewer cells than expected | Cells without a row in the metadata CSV are dropped. Check that its `barcode` column holds the names in the input (before `--barcode_delimiter` renames them), or give `--barcode_column` |
| `--batch-key donor is not an obs column` | `--hvg_batch_key` names a column the dataset lacks |

## Feature selection

| Message | What to do |
|---|---|
| `only 812 highly variable genes: raise --n-top-genes` | Fewer genes passed the cut-off than PCA needs. Raise `--hvg_n_top_genes`, or try another `--hvg_flavor` |
| `only 1 features selected: lower the quantile filters` | Too few ATAC features have values after `--accessible_filter_lower_quantile` and `--accessible_filter_upper_quantile`. Lower them, or check the counts key |
| `Run pca: hvg_flavor seurat selects on log-normalised values, but select_on counts selects on the counts: …` | `seurat` and `cell_ranger` need the normalised values. Use `hvg_flavor: seurat_v3`, `seurat_v3_paper` or `pearson_residuals`, or leave `select_on` at `normalized`; with `normalize: pearson_residuals` or `pflog`, which select on the counts only, set a count flavour |
| `Route gex:pca: normalize pflog stores every value, so it writes only the genes a selection on the counts keeps, …` | The dense normalisations (`pearson_residuals`, `pflog`) take `select_on: counts` only. Leave `select_on` out, or, in a grid over `normalize`, give the combination its own entry |
| `Route gex:pca: select_on normalized needs a normalize step, and this run has normalize none (…)` | Without a normalisation the selection reads the counts. Leave `select_on` out, or, in a grid over `normalize`, give the combination without one its own entry |
| `Route gex:pca with these steps does not read select_on (select_on places a selection, and its runs select nothing)` | The entry has `select: none`. Drop `select_on`; likewise a parameter of a step the entry leaves out (`log1pnorm_target_sum` with `normalize: none`) |
| `Route atac:lsi: select takes accessible or none, not hvg` | `normalize` and `select` take their modality's steps ([Routes and steps](reference/routes.md#a-runs-steps)) |
| `cannot compute PCA of 3 cells x 2 genes` (likewise for LSI and the spectral embedding) | The dataset is too small for the method: too few cells or features |

## Spectral embedding

| Message | What to do |
|---|---|
| `no cell shares a feature with another cell: the spectral embedding is empty` | Every cell is isolated in the selected features: select more (`--accessible_n_features`), or check that the ATAC counts are the right matrix |
| `the matrix holds negative values: cosine similarities would be negative, which the spectral embedding's graph cannot take` | The matrix before the embedding has negative values: the counts key points at a scaled or centred matrix. Point `--atac_counts_key` at the counts |
| `no positive eigenvalue among the 50 computed: the spectral embedding is empty` | With `--spectral_weighted_by_sd`, only positive eigenvalues are kept, and there were none. Usually the same cause as above |

Cells that share no feature with any other cell are placed at the origin, not refused; the step's summary counts them
(`n_isolated`, [Spectral](methods/embedding/spectral.md)).

## GPU

| Message or symptom | What to do |
|---|---|
| GPU tasks wait for hours | The GPU queue is busy. On the Sanger farm, check `bqueues gpu tiger22-inference cub22-inference` and try `--gpu_queue tiger22-inference --costcode s4690`, or run small data on the CPU (`--engine cpu`) ([GPU, engines and queues](guides/engines.md)) |
| `--gpu was given but no GPU is visible` | The task ran without a GPU: the container engine did not pass one through. Check that the profile asks for GPUs (`-profile sanger` does) |
| `--gpu was given but jax bound to the CPU (...): no usable GPU` | scib-metrics' jax could not use the GPU, and the task fails rather than run slowly on the CPU. Usually the node's driver or GPU model: on the Sanger farm, `--gpu_gmem` of 40000 or more keeps tasks off V100s |
| `1350000000 non-zeros overflow cuSPARSE's int32 indices: run lsi on CPU` | GPU paths refuse matrices with 2<sup>31</sup> or more stored values. Set that step's engine to `cpu` (`--lsi_engine cpu`) |

## Starting from embeddings

| Message | What to do |
|---|---|
| `data.h5ad has no obsm['X_scvi'] (it has X_pca, X_umap)` | The sheet's `key` is not in that file. Use one of the keys listed |
| `scvi: 120 cells are not in the dataset (e.g. AAAC…)` | The embedding holds cells the counts object lacks, or names them differently. Embeddings are matched by cell name, so both files need the same names |
| `Run scvi of atlas.gex: 25 of the dataset's cells are not in its embedding, which must hold every cell of the counts object (adata)` | The embedding was computed on fewer cells than the counts object holds. Subset the counts object to the embedding's cells, or embed every cell |

## scib

| Message or symptom | What to do |
|---|---|
| A dataset has no `scib/` folder | It has one batch in `--batch_key`. scib scores only datasets with two or more |
| `1 batch in sample and no labels: nothing to score` | The dataset has neither batches nor labels to score |
| A table has no Total | No cell had a label in `--label_key`, so only the batch metrics were computed, and Total needs both ([Scoring with scib](guides/scib.md)) |
| kBET differs between two runs on the same embedding | kBET is not reproducible (0.462 and 0.489 on the same embedding); the other metrics agree to 1e-4 |

## Figures

| Message or symptom | What to do |
|---|---|
| A warning that a key is skipped | A `--plot_color_by` key is not an obs column or gene of that dataset. Other datasets that have it still use it |
| `genes were asked for but there is no X to read them from` | Genes are drawn from the counts, and the counts object has no matrix at `--gex_counts_key` |

## Reruns

| Symptom | Cause |
|---|---|
| `-resume` reruns everything | It was launched from another folder or checkout: a run's cache is in its launch folder (`.nextflow/`), and a task's hash includes the path of its module's scripts |
| `-resume` reruns one step and everything after it | That step's parameters, its input or its module's script changed |

## Containers

| Symptom | What to do |
|---|---|
| Pulling an image fails with `no space left on device` | The image is unpacked in a temporary folder that is too small (the scib-metrics image is 3.7 GB). Point `SINGULARITY_TMPDIR` (or `APPTAINER_TMPDIR`) at a larger disk, and `NXF_SINGULARITY_CACHEDIR` at a shared cache |
