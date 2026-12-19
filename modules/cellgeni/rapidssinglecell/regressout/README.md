# cellgeni/rapidssinglecell/regressout

Residual regression of an RNA matrix (normally the log-normalised highly variable genes): regresses obs covariates out of each gene with rapids-singlecell's pp.regress_out, on a GPU, and writes the residuals as a dense float32 X with the cell and gene names. cellgeni/scanpy/regressout is the CPU module, with the same options and outputs.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

It runs on a GPU only: the module sets `accelerator 1` and uses the CUDA 12 image
`quay.io/cellgeni/rapids-singlecell:0.18.1`, tested on A100, H100 and L40S cards (its RAPIDS libraries have no kernels
for V100s). With Singularity or Apptainer the container needs `--nv`: nf-sc-embedding adds it to every task with an
accelerator (`conf/base.config`), and another pipeline sets `containerOptions` for the process.

## Usage

```groovy
include { RAPIDSSINGLECELL_REGRESSOUT } from './modules/cellgeni/rapidssinglecell/regressout'

RAPIDSSINGLECELL_REGRESSOUT(channel.of(record(id: …, nnz: …, adata: …, matrix: …, selected: …, rapidssinglecell_regressout_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `nnz` | integer | Optional number of stored values of the input's largest matrix (from cellgeni/anndata/inspect). The task does not use it; memory config can scale with it. |
| `adata` | file | The dataset, whose obs holds the covariates (and whose counts give total_counts and n_genes_by_counts when obs lacks them); also the matrix when `matrix` is null. |
| `matrix` | file | Optional object with the matrix to correct (normally scanpy/hvg's or scanpy/log1pnorm's output), matched to `adata` by cell name. |
| `selected` | file | Optional feature mask (var['selected'], e.g. from scanpy/hvg), matched by name; corrects those genes only. |
| `rapidssinglecell_regressout_args` | string | Per-item options (--keys, required, --matrix-key, --counts-key); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `regressed` | file | The residuals, a dense float32 X with the cell and gene names. |
| `summary` | file | The step summary. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
