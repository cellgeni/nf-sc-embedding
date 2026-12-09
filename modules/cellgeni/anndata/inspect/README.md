# cellgeni/anndata/inspect

Summarises an AnnData store without loading its matrices: cells, features, the stored values of its largest matrix (nnz, which memory requests can be sized by), and the value counts of a batch and a label column. Fails on duplicate cell names.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record (nf-core typed-records convention); `meta` passes through unchanged.

## Usage

```groovy
include { ANNDATA_INSPECT } from './modules/cellgeni/anndata/inspect'

ANNDATA_INSPECT(channel.of(record(id: …, meta: …, adata: …, anndata_inspect_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `adata` | file | AnnData store. |
| `anndata_inspect_args` | string | Optional per-item options (--batch-key, --label-key); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `summary` | file | The summary, `<prefix>.inspect.json`. |
| `n_obs` | string | Number of cells. |
| `n_batches` | string | Number of batch values (1 without the column). |
| `nnz` | string | Stored values of the largest matrix (X, raw/X or a layer); every value of a dense one. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
