# cellgeni/scvitools/multivi

MultiVI, a variational autoencoder of a multiome dataset's RNA counts and ATAC accessibility on the same cells (matched by name), trained with scvi-tools on CPU or GPU (one image); its latent means are one embedding of both, obsm['X_multivi'], and it writes the trained model too.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

## Usage

```groovy
include { SCVITOOLS_MULTIVI } from './modules/cellgeni/scvitools/multivi'

SCVITOOLS_MULTIVI(channel.of(record(id: …, engine: …, nnz: …, gex: …, gex_features: …, gex_selected: …, atac: …, atac_features: …, atac_selected: …, scvitools_multivi_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `engine` | string | Optional engine, gpu or cpu (the default); gpu gives the task an accelerator and fails without a GPU. |
| `nnz` | integer | Optional stored values of the two counts objects, for memory config. |
| `gex` | file | The RNA counts object. |
| `gex_features` | file | Optional object whose var_names are the gex run's genes. |
| `gex_selected` | file | Optional gene mask of gex (var['selected']). |
| `atac` | file | The ATAC counts object, on the same cells. |
| `atac_features` | file | Optional object whose var_names are the atac run's peaks. |
| `atac_selected` | file | Optional peak mask of atac (var['selected']). |
| `scvitools_multivi_args` | string | Per-item options (--gex-key, --atac-key, --batch-key, --n-hidden, --n-latent, --max-epochs, --seed); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `embedding` | file | Slim embedding, obsm['X_multivi'] (float32, the latent means). |
| `model` | directory | The trained MultiVI model (model.pt, without the data) and history.csv. |
| `summary` | file | The step summary (JSON). |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
