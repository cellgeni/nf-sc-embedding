# cellgeni/adata/convert

Converts a single-cell matrix (10x .h5 including multiome, 10x mtx folder, h5ad, zarr, loom, MuData and more) to an AnnData .h5ad or .zarr store with adata-cli, streaming from disk.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record (nf-core typed-records convention); `meta` passes through unchanged.

## Usage

```groovy
include { ADATA_CONVERT } from './modules/cellgeni/adata/convert'

ADATA_CONVERT(channel.of(record(id: …, meta: …, source: …, adata_convert_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `source` | file | Matrix to convert, staged under input/. |
| `adata_convert_args` | string | Optional per-item options (e.g. --feature-type "Gene Expression" --var-names gene_symbols --make-unique); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `adata` | file | The converted store, `<prefix>.<ext.extension or h5ad>`. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
