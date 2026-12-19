# cellgeni/cuml/tsne

t-SNE of an embedding into a slim object with obsm['X_tsne'], on a GPU; reads the embedding only. cuML's TSNE, called directly and set as cellgeni/opentsne/tsne (the CPU module, with the same options and outputs) sets openTSNE: exact neighbours, PCA initialisation, 250 iterations at early exaggeration 12 and then 500, cuML's adaptive mode off. Not fully deterministic, even with a seed.

It runs on a GPU only: the module sets `accelerator 1` and uses the CUDA 12 image
`quay.io/cellgeni/rapids-singlecell:0.18.1` (cuML 26.6), tested on A100, H100 and L40S cards (its RAPIDS libraries have
no kernels for V100s). With Singularity or Apptainer the container needs `--nv`: nf-sc-embedding adds it to every task
with an accelerator (`conf/base.config`), and another pipeline sets `containerOptions` for the process.

It calls cuML's `TSNE` itself rather than rapids-singlecell's `tl.tsne`, which sets no initialisation (cuML's default
is random) and leaves cuML's adaptive mode on: that mode retunes the perplexity, the neighbour count and the learning
rate for the dataset size. One difference with openTSNE remains: cuML's learning rate doubles after the early
exaggeration (n/12, then n/6), where openTSNE's goes from n/12 to n.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

## Usage

```groovy
include { CUML_TSNE } from './modules/cellgeni/cuml/tsne'

CUML_TSNE(channel.of(record(id: …, embedding: …, embedding_key: …, cuml_tsne_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `embedding` | file | Slim embedding object. |
| `embedding_key` | string | obsm key of the embedding (default: the first one). |
| `cuml_tsne_args` | string | Optional per-item options (--perplexity, --seed); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `tsne` | file | The slim t-SNE object. |
| `summary` | file | The step summary. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
