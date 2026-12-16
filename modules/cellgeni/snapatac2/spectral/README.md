# cellgeni/snapatac2/spectral

Spectral embedding of ATAC counts into a slim embedding (cell names, obsm['X_spectral'], uns['spectral_eigenvalue']). snapATAC2 on CPU, a CuPy port of its cosine algorithm when the task has an accelerator. Cells similar to no other cell (most have no counts in the features) are embedded at the origin.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record (nf-core typed-records convention); `meta` passes through unchanged.

## Usage

```groovy
include { SNAPATAC2_SPECTRAL } from './modules/cellgeni/snapatac2/spectral'

SNAPATAC2_SPECTRAL(channel.of(record(id: …, meta: …, adata: …, selected: …, snapatac2_spectral_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `adata` | file | ATAC object. |
| `selected` | file | Feature mask from snapatac2/selectfeatures (var['selected']), matched by name. |
| `snapatac2_spectral_args` | string | Optional per-item options (--counts-key, --n-comps, --distance-metric, --no-weighted-by-sd, --sample-size, --seed); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `embedding` | file | The slim embedding. |
| `summary` | file | The step summary. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
