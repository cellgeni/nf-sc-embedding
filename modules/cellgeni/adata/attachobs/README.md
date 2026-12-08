# cellgeni/adata/attachobs

Attaches cell metadata to an AnnData store's obs and/or makes its barcodes unique per sample, with adata-cli and duckdb.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record (nf-core typed-records convention); `meta` passes through unchanged.

## Usage

```groovy
include { ADATA_ATTACHOBS } from './modules/cellgeni/adata/attachobs'

ADATA_ATTACHOBS(channel.of(record(id: …, meta: …, adata: …, metadata: …, sample_id: …, adata_attachobs_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `adata` | file | AnnData store. |
| `metadata` | file | Optional metadata CSV with a barcode column. |
| `sample_id` | string | Sample id for barcode suffixes and per-sample metadata rows (default id). |
| `adata_attachobs_args` | string | Optional per-item options (--barcode-column, --join, --delimiter, --sample-column, --allow-dtype-change); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `adata` | file | The annotated store. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
