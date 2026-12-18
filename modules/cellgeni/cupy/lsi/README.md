# cellgeni/cupy/lsi

LSI of an ATAC matrix (the truncated SVD that follows TF-IDF, normally of atac/tfidf's output) into a slim embedding (cell names, obsm['X_lsi'], uns['lsi']), with cupyx's svds on a GPU, for matrices of fewer than 2^31 stored values. cellgeni/atac/lsi is the CPU module, with the same options and outputs.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

It runs on a GPU only: the module sets `accelerator 1` and uses the CUDA 12 image
`quay.io/cellgeni/rapids-singlecell:0.18.1`, tested on A100, H100 and L40S cards (its RAPIDS libraries have no kernels
for V100s). With Singularity or Apptainer the container needs `--nv`: nf-sc-embedding adds it to every task with an
accelerator (`conf/base.config`), and another pipeline sets `containerOptions` for the process.

## Usage

```groovy
include { CUPY_LSI } from './modules/cellgeni/cupy/lsi'

CUPY_LSI(channel.of(record(id: …, nnz: …, adata: …, selected: …, cupy_lsi_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `nnz` | integer | Optional number of stored values of the input's largest matrix (from cellgeni/anndata/inspect). The task does not use it; memory config can scale with it. |
| `adata` | file | ATAC object holding the matrix to decompose (normally atac/tfidf's output). |
| `selected` | file | Optional feature mask (var['selected'], e.g. from snapatac2/selectfeatures), matched by name; the SVD is of the selected features. |
| `cupy_lsi_args` | string | Optional per-item options (--matrix-key, --n-comps, --no-scale-embeddings, --drop-first, --seed); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `embedding` | file | The slim embedding. |
| `summary` | file | The step summary. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
