# cellgeni/adata/split

Splits an AnnData store into one store per value of an obs column with adata-cli.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record (nf-core typed-records convention); `meta` passes through unchanged.

## Usage

```groovy
include { ADATA_SPLIT } from './modules/cellgeni/adata/split'

ADATA_SPLIT(channel.of(record(id: …, meta: …, adata: …, split_by: …, adata_split_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `adata` | file | AnnData store. |
| `split_by` | string | obs column to split on. |
| `adata_split_args` | string | Optional per-item options (e.g. --min-size 50); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `parts` | file | One store per value, `<prefix>/<value>.h5ad`. |
| `manifest` | file | The CSV listing the parts. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
