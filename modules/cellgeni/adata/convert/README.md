# cellgeni/adata/convert

Converts a single-cell matrix (10x .h5 including multiome, 10x mtx folder, h5ad, zarr, loom, MuData and more) with adata-cli, streaming from disk, to the format `to` names (h5ad by default). Can also rename cells per sample and label them (--key, --index-unique, --label).

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record (nf-core typed-records convention); `meta` passes through unchanged.

## Usage

```groovy
include { ADATA_CONVERT } from './modules/cellgeni/adata/convert'

ADATA_CONVERT(channel.of(record(id: …, meta: …, source: …, to: …, adata_convert_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `source` | file | Matrix to convert, staged under input/. |
| `to` | string | Optional output format, as adata-cli's --to: h5ad (default), zarr, mudata, 10x-h5, loom or 10x-mtx. |
| `adata_convert_args` | string | Optional per-item options (e.g. --feature-type "Gene Expression", or --key S1 --index-unique _ --label sample); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `adata` | file | The converted output: `<prefix>.<extension of to>` (.h5ad, .zarr, .h5mu, .h5, .loom), or the folder `<prefix>` for 10x-mtx. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
