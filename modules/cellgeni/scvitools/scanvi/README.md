# cellgeni/scvitools/scanvi

scANVI, scVI with cell-type labels, trained with scvi-tools on CPU or GPU (one image) from a trained scVI model; cells without a label are kept, unlabelled. Its latent means are the embedding, obsm['X_scanvi'], and it writes the trained model too.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

## Usage

```groovy
include { SCVITOOLS_SCANVI } from './modules/cellgeni/scvitools/scanvi'

SCVITOOLS_SCANVI(channel.of(record(id: …, engine: …, nnz: …, adata: …, features: …, selected: …, model: …, scvitools_scanvi_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `engine` | string | Optional engine, gpu or cpu (the default); gpu gives the task an accelerator and fails without a GPU. |
| `nnz` | integer | Optional stored values of the counts object, for memory config. |
| `adata` | file | The counts object the scVI model was trained on. |
| `features` | file | Optional object whose var_names are the scVI model's genes. |
| `selected` | file | Optional gene mask of adata (var['selected']) the scVI model was trained on. |
| `model` | directory | The trained scVI model's folder (SCVITOOLS_SCVI's model). |
| `scvitools_scanvi_args` | string | Per-item options (--counts-key, --label-key, --max-epochs, --seed); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `embedding` | file | Slim embedding, obsm['X_scanvi'] (float32, the latent means). |
| `model` | directory | The trained scANVI model (model.pt, without the data) and history.csv. |
| `summary` | file | The step summary (JSON). |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
