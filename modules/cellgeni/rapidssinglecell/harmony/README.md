# cellgeni/rapidssinglecell/harmony

Harmony batch correction of a slim embedding (normally a PCA or LSI) for an obs column of the dataset, matched by cell name, with rapids-singlecell's harmony_integrate (flavour harmony2) on a GPU; writes a slim embedding with obsm['X_harmony']. cellgeni/harmonypy/harmony is the CPU module, with the same options and outputs.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

It runs on a GPU only: the module sets `accelerator 1` and uses the CUDA 12 image
`quay.io/cellgeni/rapids-singlecell:0.18.1`, tested on A100, H100 and L40S cards (its RAPIDS libraries have no kernels
for V100s). With Singularity or Apptainer the container needs `--nv`: nf-sc-embedding adds it to every task with an
accelerator (`conf/base.config`), and another pipeline sets `containerOptions` for the process.

## Usage

```groovy
include { RAPIDSSINGLECELL_HARMONY } from './modules/cellgeni/rapidssinglecell/harmony'

RAPIDSSINGLECELL_HARMONY(channel.of(record(id: …, adata: …, embedding: …, embedding_key: …, rapidssinglecell_harmony_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `adata` | file | The dataset, whose obs holds the batch column (read without its matrices). |
| `embedding` | file | Slim embedding to correct (cell names and obsm). |
| `embedding_key` | string | Optional obsm key of the embedding (default its first entry). |
| `rapidssinglecell_harmony_args` | string | Per-item options (--batch-key, required, --theta, --max-iter, --seed); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `embedding` | file | The corrected slim embedding, obsm['X_harmony']. |
| `summary` | file | The step summary. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
