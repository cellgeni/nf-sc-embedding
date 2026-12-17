# cellgeni/anndata/assemble

Writes a copy of a dataset object with the embeddings of slim objects in obsm, matched by cell name.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record (nf-core typed-records convention); `meta` passes through unchanged.

## Usage

```groovy
include { ANNDATA_ASSEMBLE } from './modules/cellgeni/anndata/assemble'

ANNDATA_ASSEMBLE(channel.of(record(id: …, meta: …, adata: …, embeddings: …, names: …, anndata_assemble_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `adata` | file | Dataset object. |
| `embeddings` | file | Slim objects; each one's first obsm entry is copied. |
| `names` | list | obsm names, in the order of embeddings (X_ is prefixed when missing); an entry the dataset object already has is replaced, with a warning. |
| `anndata_assemble_args` | string | Optional per-item options (none yet); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `assembled` | file | The assembled object, `<prefix>.h5ad`. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
