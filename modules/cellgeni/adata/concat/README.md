# cellgeni/adata/concat

Concatenates AnnData stores along cells with adata-cli, streaming one input at a time; optionally records each cell's input in an obs column.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record (nf-core typed-records convention); `meta` passes through unchanged.

## Usage

```groovy
include { ADATA_CONCAT } from './modules/cellgeni/adata/concat'

ADATA_CONCAT(channel.of(record(id: …, meta: …, adatas: …, keys: …, label: …, adata_concat_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `adatas` | file | AnnData stores, in order; each is staged in its own directory. |
| `keys` | list | Names of the inputs, in the same order. |
| `label` | string | Optional obs column for the keys; skipped when every input already has it. |
| `adata_concat_args` | string | Optional per-item options (--join (default outer), --index-unique, --merge, --uns-merge); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `adata` | file | The concatenated store, `<prefix>.h5ad`. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
