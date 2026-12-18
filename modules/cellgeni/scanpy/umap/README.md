# cellgeni/scanpy/umap

UMAP of an embedding on its kNN graph (a slim object as SCANPY_NEIGHBORS writes it) into a slim object with obsm['X_umap']; reads the embedding and the graph only. scanpy, on CPU; cellgeni/rapidssinglecell/umap is the GPU module, with the same options and outputs.

It does not build the graph: it takes it as the `neighbors` input (from cellgeni/scanpy/neighbors or
cellgeni/rapidssinglecell/neighbors), so a graph is computed once and shared by UMAP and anything else that needs it.
`--n-neighbors` and `--metric` belong to those modules.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

## Usage

```groovy
include { SCANPY_UMAP } from './modules/cellgeni/scanpy/umap'

SCANPY_UMAP(channel.of(record(id: …, embedding: …, embedding_key: …, neighbors: …, scanpy_umap_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `embedding` | file | Slim embedding object. |
| `embedding_key` | string | obsm key of the embedding (default: the first one). |
| `neighbors` | file | The embedding's kNN graph: a slim object with obsp connectivities and distances and uns['neighbors'], holding the embedding's cells. |
| `scanpy_umap_args` | string | Optional per-item options (--min-dist, --seed); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `umap` | file | The slim UMAP object. |
| `summary` | file | The step summary. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
