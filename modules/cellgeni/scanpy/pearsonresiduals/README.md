# cellgeni/scanpy/pearsonresiduals

Computes analytic Pearson residuals of the counts (Lause et al. 2021; scanpy's experimental normalize_pearson_residuals) into a normalised object (X the clipped residuals, dense float32, the cell names and the genes, no counts). The expected counts' totals are over every gene; with a feature mask, only the selected genes are written. Every residual is stored: the output takes cells x genes x 4 bytes. CPU only.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

## Usage

```groovy
include { SCANPY_PEARSONRESIDUALS } from './modules/cellgeni/scanpy/pearsonresiduals'

SCANPY_PEARSONRESIDUALS(channel.of(record(id: …, nnz: …, adata: …, selected: …, scanpy_pearsonresiduals_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `nnz` | integer | Optional number of stored values of the input's largest matrix (from cellgeni/anndata/inspect). The task does not use it; memory config can scale with it. |
| `adata` | file | RNA object with whole-number counts. |
| `selected` | file | Optional feature mask (var['selected'], e.g. from scanpy/hvg), matched by name. Only the selected genes are written; the totals stay over every gene. |
| `scanpy_pearsonresiduals_args` | string | Optional per-item options (--counts-key, --theta, --clip); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `normalized` | file | The normalised object, X dense float32. |
| `summary` | file | The step summary. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
