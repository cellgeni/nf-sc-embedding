# cellgeni/scvitools/peakvi

PeakVI, a variational autoencoder of ATAC peak accessibility trained with scvi-tools on CPU or GPU (one image); its latent means are the embedding, obsm['X_peakvi'], and its decoder models the batch column when given one. Reads the counts in the run's peaks and writes the trained model too.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

## Usage

```groovy
include { SCVITOOLS_PEAKVI } from './modules/cellgeni/scvitools/peakvi'

SCVITOOLS_PEAKVI(channel.of(record(id: …, engine: …, nnz: …, adata: …, features: …, selected: …, scvitools_peakvi_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `engine` | string | Optional engine, gpu or cpu (the default); gpu gives the task an accelerator and fails without a GPU. |
| `nnz` | integer | Optional stored values of the counts object, for memory config. |
| `adata` | file | The counts object (non-negative integers in X or the element --counts-key names). |
| `features` | file | Optional object whose var_names are the run's peaks (the matrix the step before it wrote). |
| `selected` | file | Optional peak mask of adata (var['selected']). |
| `scvitools_peakvi_args` | string | Per-item options (--counts-key, --batch-key, --n-hidden, --n-latent, --max-epochs, --seed); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `embedding` | file | Slim embedding, obsm['X_peakvi'] (float32, the latent means). |
| `model` | directory | The trained PeakVI model (model.pt, without the data) and history.csv. |
| `summary` | file | The step summary (JSON). |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
