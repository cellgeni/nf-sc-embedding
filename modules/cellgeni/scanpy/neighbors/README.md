# cellgeni/scanpy/neighbors

The k-nearest-neighbour graph of an embedding into a slim object with obsp['connectivities'], obsp['distances'] and
uns['neighbors']; reads the embedding only. Exact search on both engines, so they give the same graph: scikit-learn
on CPU, rapids-singlecell's brute force when the task has an accelerator.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record (nf-core typed-records convention); `meta` passes through unchanged.

Version 0.2.0 follows 1.0.0 from cellgeni/nf-metacells. The input is now a typed record with `meta`, the per-item
options are in `scanpy_neighbors_args`, the output is always a slim object, and the search is exact on CPU as well
(scanpy's own choice above 4,096 cells is pynndescent, which is approximate and depends on its seed).

## Usage

```groovy
include { SCANPY_NEIGHBORS } from './modules/cellgeni/scanpy/neighbors'

SCANPY_NEIGHBORS(channel.of(record(id: …, meta: …, embedding: …, embedding_key: …, scanpy_neighbors_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `embedding` | file | Slim embedding object. |
| `embedding_key` | string | obsm key of the embedding (default: the first one). |
| `scanpy_neighbors_args` | string | Optional per-item options (--n-neighbors, --metric); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `neighbors` | file | The slim graph object (cell names, obsp connectivities and distances, uns['neighbors']). |
| `summary` | file | The step summary. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

- `--n-neighbors`: neighbours per cell, the cell itself included (default 15; fewer when the embedding has fewer
  cells).
- `--metric`: distance (default euclidean).

Connectivities use UMAP's kernel, as `sc.pp.neighbors(method="umap")`. An embedding with missing values is refused.

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
