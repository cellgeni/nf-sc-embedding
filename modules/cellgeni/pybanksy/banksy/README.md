# cellgeni/pybanksy/banksy

BANKSY with pybanksy, on CPU: each cell's expression beside its spatial neighbours' mean and a gradient of it, z-scored and weighted by the neighbourhood's share, then principal components of the whole, obsm['X_banksy']. A cell's neighbours are cells of its own slice.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

## Usage

```groovy
include { PYBANKSY_BANKSY } from './modules/cellgeni/pybanksy/banksy'

PYBANKSY_BANKSY(channel.of(record(id: …, nnz: …, adata: …, selected: …, coordinates: …, pybanksy_banksy_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `nnz` | integer | Optional stored values of the matrix, for memory config. |
| `adata` | file | The matrix object, normally the log-normalised genes of the step before it (X or the element --matrix-key names). |
| `selected` | file | Optional gene mask of adata (var['selected']). |
| `coordinates` | file | The counts object, with the cells' coordinates in obsm and their slices in obs. |
| `pybanksy_banksy_args` | string | Per-item options (--matrix-key, --spatial-key, --slice-key, --lambda, --k-geom, --max-m, --nbr-weight-decay, --n-comps, --seed); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `embedding` | file | Slim embedding, obsm['X_banksy'] (float32). |
| `summary` | file | The step summary (JSON). |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
