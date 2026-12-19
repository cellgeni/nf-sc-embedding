# cellgeni/scvitools/scvi

scVI, a variational autoencoder of RNA counts trained with scvi-tools on CPU or GPU (one image); its latent means are the embedding, obsm['X_scvi'], and its decoder models the batch column when given one. Reads the counts in the run's genes and writes the trained model too.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

## Usage

```groovy
include { SCVITOOLS_SCVI } from './modules/cellgeni/scvitools/scvi'

SCVITOOLS_SCVI(channel.of(record(id: …, engine: …, nnz: …, adata: …, features: …, selected: …, scvitools_scvi_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `engine` | string | Optional engine, gpu or cpu (the default); gpu gives the task an accelerator and fails without a GPU. |
| `nnz` | integer | Optional stored values of the counts object, for memory config. |
| `adata` | file | The counts object (non-negative integers in X or the element --counts-key names). |
| `features` | file | Optional object whose var_names are the run's genes (the matrix the step before it wrote). |
| `selected` | file | Optional gene mask of adata (var['selected']). |
| `scvitools_scvi_args` | string | Per-item options (--counts-key, --batch-key, --categorical-covariate-keys, --continuous-covariate-keys, --n-latent, --n-hidden, --n-layers, --dropout-rate, --gene-likelihood, --max-epochs, --batch-size, --lr, --seed); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `embedding` | file | Slim embedding, obsm['X_scvi'] (float32, the latent means). |
| `model` | directory | The trained scVI model, as scvi-tools saves it (model.pt, without the data), and history.csv, the training curves per epoch. |
| `summary` | file | The step summary (JSON). |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
