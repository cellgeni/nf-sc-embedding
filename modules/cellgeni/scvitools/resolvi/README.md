# cellgeni/scvitools/resolvi

ResolVI, a variational model of spatial RNA counts trained with scvi-tools on CPU or GPU (one image), which separates each cell's own expression from counts its spatial neighbours spilled into it and background; its latent means are the embedding, obsm['X_resolvi']. A cell's neighbours are cells of its own slice. Writes the trained model too.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

## Usage

```groovy
include { SCVITOOLS_RESOLVI } from './modules/cellgeni/scvitools/resolvi'

SCVITOOLS_RESOLVI(channel.of(record(id: …, engine: …, nnz: …, adata: …, features: …, selected: …, scvitools_resolvi_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `engine` | string | Optional engine, gpu or cpu (the default); gpu gives the task an accelerator and fails without a GPU. |
| `nnz` | integer | Optional stored values of the counts object, for memory config. |
| `adata` | file | The counts object (non-negative integers in X or the element --counts-key names), with the cells' coordinates in obsm. |
| `features` | file | Optional object whose var_names are the run's genes (the matrix the step before it wrote). |
| `selected` | file | Optional gene mask of adata (var['selected']). |
| `scvitools_resolvi_args` | string | Per-item options (--counts-key, --spatial-key, --slice-key, --batch-key, --n-neighbors, --n-latent, --n-hidden, --n-hidden-encoder, --n-layers, --dropout-rate, --dispersion, --gene-likelihood, --max-epochs, --batch-size, --lr, --seed); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `embedding` | file | Slim embedding, obsm['X_resolvi'] (float32, the latent means; cells without counts at the origin). |
| `model` | directory | The trained ResolVI model, as scvi-tools saves it (model.pt, without the data), and history.csv, the training curves per epoch. |
| `summary` | file | The step summary (JSON). |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
