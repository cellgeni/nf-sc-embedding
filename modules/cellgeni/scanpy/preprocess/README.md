# cellgeni/scanpy/preprocess

Normalises total counts, log1p-transforms and selects highly variable genes of an RNA object into a prepared object (selected genes only, X log-normalised, layers['counts'] their counts). scanpy on CPU, rapids-singlecell when the task has an accelerator.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record (nf-core typed-records convention); `meta` passes through unchanged.

## Usage

```groovy
include { SCANPY_PREPROCESS } from './modules/cellgeni/scanpy/preprocess'

SCANPY_PREPROCESS(channel.of(record(id: …, meta: …, adata: …, scanpy_preprocess_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `adata` | file | RNA object with whole-number counts. |
| `scanpy_preprocess_args` | string | Optional per-item options (--counts-key, --target-sum, --flavor, --n-top-genes, --batch-key); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `prepared` | file | The prepared object. |
| `summary` | file | The step summary. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
