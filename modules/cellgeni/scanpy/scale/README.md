# cellgeni/scanpy/scale

Scaling of an RNA matrix (normally the log-normalised highly variable genes, or their residuals), each gene across all cells or within each group of an obs column: z-scores (scanpy's pp.scale, once per group) or robust scores, (x - median) / (1.4826 MAD), with the gene's standard deviation where its MAD is 0; both clipped at --max-value. Writes a dense float32 X with the cell and gene names. On CPU.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

## Usage

```groovy
include { SCANPY_SCALE } from './modules/cellgeni/scanpy/scale'

SCANPY_SCALE(channel.of(record(id: …, nnz: …, adata: …, matrix: …, selected: …, scanpy_scale_args: '--method robust --by sample --max-value 10', output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `nnz` | integer | Optional number of stored values of the input's largest matrix (from cellgeni/anndata/inspect). The task does not use it; memory config can scale with it. |
| `adata` | file | The dataset, whose obs holds the groups (`--by`); also the matrix when `matrix` is null. |
| `matrix` | file | Optional object with the matrix to scale (normally scanpy/hvg's, scanpy/log1pnorm's or scanpy/regressout's output), matched to `adata` by cell name. |
| `selected` | file | Optional feature mask (var['selected'], e.g. from scanpy/hvg), matched by name; scales those genes only. |
| `scanpy_scale_args` | string | Per-item options (below); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `scaled` | file | The scaled values, a dense float32 X with the cell and gene names. |
| `summary` | file | The step summary, with each group's size, its constant genes and, for robust scores, the genes scaled by their standard deviation (`sd_fallback`). |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Options

| Option | Default | Description |
|---|---|---|
| `--method` | (required) | `zscore`: (x − mean) / sd, the sample standard deviation. `robust`: (x − median) / (1.4826 MAD); a gene whose MAD is 0 in a group is divided by its standard deviation there. |
| `--by` | all cells | obs column whose groups are scaled separately; a group needs 2 cells or more. |
| `--max-value` | no clipping | clips the scaled values to [−max, max]. |
| `--matrix-key` | `X` | the element holding the matrix: `X`, `layers/<name>` or `raw/X`. |

A gene that is constant in a group becomes 0 there.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
