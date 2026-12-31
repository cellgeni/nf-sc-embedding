# cellgeni/bivi

biVI, a variational autoencoder of each gene's unspliced and spliced counts trained with scvi-tools on CPU or GPU (one image), whose decoder gives the parameters of a model of transcription (bursty, extrinsic or constitutive), splicing and degradation; its latent means are the embedding, obsm['X_bivi'], and its decoder models the batch column when given one. Reads the counts in the run's genes and writes the trained model too.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

The image, `quay.io/cellgeni/bivi:0.1.1`, is built from
[`docker/bivi/Dockerfile`](https://github.com/cellgeni/nf-sc-embedding/blob/main/docker/bivi/Dockerfile): the bivi
package 0.1.1 ([cellgeni/biVI](https://github.com/cellgeni/biVI), biVI's code from
[pachterlab/CGCCP_2023](https://github.com/pachterlab/CGCCP_2023) at commit 8e4b6c9, BSD-2-Clause) on the pipeline's
scvi-tools image.

## Usage

```groovy
include { BIVI } from './modules/cellgeni/bivi'

BIVI(channel.of(record(id: …, engine: …, nnz: …, adata: …, features: …, selected: …, bivi_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `engine` | string | Optional engine, gpu or cpu (the default); gpu gives the task an accelerator and fails without a GPU. |
| `nnz` | integer | Optional stored values of the counts object, for memory config. |
| `adata` | file | The counts object, with the unspliced and spliced counts (non-negative integers) in the layers --unspliced-key and --spliced-key name. |
| `features` | file | Optional object whose var_names are the run's genes (the matrix the step before it wrote). |
| `selected` | file | Optional gene mask of adata (var['selected']). |
| `bivi_args` | string | Per-item options (--spliced-key, --unspliced-key, --mode, --batch-key, --n-latent, --n-hidden, --n-layers, --dropout-rate, --max-epochs, --batch-size, --lr, --seed); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `embedding` | file | Slim embedding, obsm['X_bivi'] (float32, the latent means). |
| `model` | directory | The trained biVI model, as scvi-tools saves it (model.pt, without the data), and history.csv, the training curves per epoch. |
| `summary` | file | The step summary (JSON), with the number of training steps skipped (`skipped_steps`): a step whose gradients are not all finite is skipped, since biVI's bursty likelihood overflows float32 in its gradient when an unspliced mean falls below about 1e-13. |

Versions go to the `versions` topic: `record(process, tool, version)`, one for biVI (the bivi package's version,
`0.1.1`) and one for scvi-tools.

## Options

| Option | Default | |
|---|---|---|
| `--spliced-key` | `layers/spliced` | Elements with the spliced counts: X or layers/&lt;name&gt;, several joined by commas, which are summed. |
| `--unspliced-key` | `layers/unspliced` | The same for the unspliced counts, such as `layers/unspliced,layers/ambiguous`. |
| `--mode` | `bursty` | The model of transcription: `bursty` (biVI's Bursty), `extrinsic` (NBcorr) or `constitutive` (Poisson). |
| `--batch-key` | | The obs column of the batch, which the decoder models; `none`, or a missing column, is one batch. |
| `--n-latent`, `--n-hidden`, `--n-layers` | 10, 128, 3 | The latent dimensions, and the encoder's and decoder's hidden units and layers. |
| `--dropout-rate` | 0.1 | |
| `--max-epochs` | scvi-tools' heuristic | 400 up to 20,000 cells, then 20,000 / cells × 400; the KL term warms up over the first half. |
| `--batch-size`, `--lr` | 128, 0.001 | |
| `--seed` | 4 | |

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
