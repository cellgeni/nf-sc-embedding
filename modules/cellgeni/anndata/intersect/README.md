# cellgeni/anndata/intersect

Cuts two AnnData stores to the cell names they share, both in the first store's cell order, so the outputs list the same cells in the same order (the paired modalities of a multiome dataset). A store that already holds exactly those cells in that order is linked, not copied.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record (nf-core typed-records convention); `meta` passes through unchanged.

A `.h5ad` store is read backed, so only the shared cells' rows are loaded; a `.zarr` store is read whole. The task
stops when the stores share no cell. adata-cli's `subset` would stream the cut, but it keeps each store's own order;
this module uses anndata until adata-cli can follow the order of a names file.

## Usage

```groovy
include { ANNDATA_INTERSECT } from './modules/cellgeni/anndata/intersect'

ANNDATA_INTERSECT(channel.of(record(id: …, meta: …, first: …, second: …, first_name: …, second_name: …, anndata_intersect_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `first` | file | The first AnnData store, whose cell order the outputs keep. |
| `second` | file | The second AnnData store, in any cell order. |
| `first_name` | string | The name of the first output, `<first_name>.h5ad`. |
| `second_name` | string | The name of the second output, `<second_name>.h5ad`. |
| `anndata_intersect_args` | string | Optional per-item options (none yet); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional prefix of the names list and the summary (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `first` | file | The first store, cut to the shared cells. |
| `second` | file | The second store, cut to the same cells, in the same order. |
| `obs_names` | file | The shared cell names, one per line, in the outputs' order. |
| `summary` | file | Cell counts (`n_first`, `n_second`, `n_shared`) and whether the second store was reordered (`second_reordered`). |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
