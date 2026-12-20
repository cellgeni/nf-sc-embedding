# cellgeni/anndata/inspect

Summarises an AnnData store without loading its matrices: cells, features, the value counts of a batch and a label column, the columns of the cells' coordinates, and its matrices. Fails on duplicate cell names.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

## Usage

```groovy
include { ANNDATA_INSPECT } from './modules/cellgeni/anndata/inspect'

ANNDATA_INSPECT(channel.of(record(id: …, adata: …, anndata_inspect_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `adata` | file | AnnData store. |
| `anndata_inspect_args` | string | Optional per-item options (--batch-key, --label-key, --spatial-key); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `summary` | file | The summary, `<prefix>.inspect.json`. |
| `n_obs` | string | Number of cells. |
| `n_batches` | string | Number of batch values (1 without the column). |
| `n_labels` | string | Distinct labels among the cells with one (0 without the column). |
| `nnz` | string | Stored values of the largest matrix (X, raw/X or a layer); every value of a dense one. |
| `n_spatial_dims` | string | Columns of the cells' coordinates, obsm[--spatial-key]; 0 without them (or without --spatial-key). |
| `elements` | string | The cells-by-features matrices (X, raw/X and layers/<name>), joined by commas. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
