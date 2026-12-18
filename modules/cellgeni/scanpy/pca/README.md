# cellgeni/scanpy/pca

PCA of an RNA matrix (normally the log-normalised highly variable genes) into a slim embedding (cell names, obsm['X_pca'], varm['PCs'], uns['pca']), with scanpy on CPU. cellgeni/rapidssinglecell/pca is the GPU module, with the same options and outputs.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

## Usage

```groovy
include { SCANPY_PCA } from './modules/cellgeni/scanpy/pca'

SCANPY_PCA(channel.of(record(id: …, nnz: …, adata: …, selected: …, scanpy_pca_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `nnz` | integer | Optional number of stored values of the input's largest matrix (from cellgeni/anndata/inspect). The task does not use it; memory config can scale with it. |
| `adata` | file | RNA object holding the matrix (normally scanpy/hvg's output). |
| `selected` | file | Optional feature mask (var['selected'], e.g. from scanpy/hvg), matched by name; PCA of those genes only. |
| `scanpy_pca_args` | string | Optional per-item options (--matrix-key, --n-comps, --scale, --scale-max-value, --no-zero-center, --svd-solver, --seed); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `embedding` | file | The slim embedding. |
| `summary` | file | The step summary. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
