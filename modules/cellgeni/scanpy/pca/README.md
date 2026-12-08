# cellgeni/scanpy/pca

PCA of a prepared RNA object into a slim embedding (cell names, obsm['X_pca'], varm['PCs'], uns['pca']). scanpy on CPU, rapids-singlecell when the task has an accelerator.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record (nf-core typed-records convention); `meta` passes through unchanged.

## Usage

```groovy
include { SCANPY_PCA } from './modules/cellgeni/scanpy/pca'

SCANPY_PCA(channel.of(record(id: …, meta: …, adata: …, scanpy_pca_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `adata` | file | Prepared object from scanpy/preprocess. |
| `scanpy_pca_args` | string | Optional per-item options (--n-comps, --scale, --scale-max-value, --no-zero-center, --svd-solver, --seed); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `embedding` | file | The slim embedding. |
| `summary` | file | The step summary. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
