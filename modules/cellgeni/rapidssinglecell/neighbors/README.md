# cellgeni/rapidssinglecell/neighbors

The k-nearest-neighbour graph of an embedding into a slim object with obsp['connectivities'], obsp['distances'] and uns['neighbors'], on a GPU; reads the embedding only. rapids-singlecell's brute-force search, which is exact, without each cell's entry for itself, so the graph is the one cellgeni/scanpy/neighbors (the CPU module) gives.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

It runs on a GPU only: the module sets `accelerator 1` and uses the CUDA 12 image
`quay.io/cellgeni/rapids-singlecell:0.18.1`, tested on A100, H100 and L40S cards (its RAPIDS libraries have no kernels
for V100s). With Singularity or Apptainer the container needs `--nv`: nf-sc-embedding adds it to every task with an
accelerator (`conf/base.config`), and another pipeline sets `containerOptions` for the process.

## Usage

```groovy
include { RAPIDSSINGLECELL_NEIGHBORS } from './modules/cellgeni/rapidssinglecell/neighbors'

RAPIDSSINGLECELL_NEIGHBORS(channel.of(record(id: …, embedding: …, embedding_key: …, rapidssinglecell_neighbors_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `embedding` | file | Slim embedding object. |
| `embedding_key` | string | obsm key of the embedding (default: the first one). |
| `rapidssinglecell_neighbors_args` | string | Optional per-item options (--n-neighbors, --metric); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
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
