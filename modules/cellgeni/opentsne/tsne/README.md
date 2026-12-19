# cellgeni/opentsne/tsne

t-SNE of an embedding into a slim object with obsm['X_tsne']; reads the embedding only. openTSNE on CPU, with its own neighbour search (exact below 1,000 cells, Annoy above), PCA initialisation and schedule (250 iterations at early exaggeration 12, then 500; learning rate n/12, then n). cellgeni/cuml/tsne is the GPU module, with the same options and outputs.

The neighbours (3 × perplexity per cell) are openTSNE's own: an exact search below 1,000 cells and Annoy, an
approximate one, above, so it stays fast on millions of cells. The gradients are Barnes-Hut below 10,000 cells and FFT
above. A dataset of 3 × perplexity cells or fewer gets the largest perplexity it allows, (n − 1) / 3.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

## Usage

```groovy
include { OPENTSNE_TSNE } from './modules/cellgeni/opentsne/tsne'

OPENTSNE_TSNE(channel.of(record(id: …, embedding: …, embedding_key: …, opentsne_tsne_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `embedding` | file | Slim embedding object. |
| `embedding_key` | string | obsm key of the embedding (default: the first one). |
| `opentsne_tsne_args` | string | Optional per-item options (--perplexity, --seed); ext.args, set by users, replaces them. |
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
