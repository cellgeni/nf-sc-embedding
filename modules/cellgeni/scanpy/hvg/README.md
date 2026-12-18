# cellgeni/scanpy/hvg

Selects highly variable genes with scanpy: into a feature mask (every gene with var['selected'] and the selection statistics, no cells), or, given a normalised object, into the selected genes of that object. Genes without counts are never selected. CPU only.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

## Usage

```groovy
include { SCANPY_HVG } from './modules/cellgeni/scanpy/hvg'

SCANPY_HVG(channel.of(record(id: …, nnz: …, adata: …, normalized: …, scanpy_hvg_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `nnz` | integer | Optional number of stored values of the input's largest matrix (from cellgeni/anndata/inspect). The task does not use it; memory config can scale with it. |
| `adata` | file | RNA object with whole-number counts (and the --batch-key column). |
| `normalized` | file | Optional normalised object of every gene (scanpy/log1pnorm), aligned by cell and gene name. seurat and cell_ranger select on it and need it; with it, the output is its selected genes instead of a mask. |
| `scanpy_hvg_args` | string | Optional per-item options (--counts-key, --flavor, --n-top-genes, --batch-key); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `selected` | file | The feature mask, or the selected genes of `normalized`. |
| `summary` | file | The step summary. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
