# cellgeni/snapatac2/multispectral

Joint spectral embedding of a multiome dataset's RNA and ATAC counts (same cells, matched by name) with snapATAC2's tl.multi_spectral on CPU: each modality's IDF-weighted cosine graph, added with equal weights, and the normalised sum's leading eigenvectors, obsm['X_multispectral'].

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

## Usage

```groovy
include { SNAPATAC2_MULTISPECTRAL } from './modules/cellgeni/snapatac2/multispectral'

SNAPATAC2_MULTISPECTRAL(channel.of(record(id: …, nnz: …, gex: …, gex_features: …, gex_selected: …, atac: …, atac_features: …, atac_selected: …, snapatac2_multispectral_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `nnz` | integer | Optional stored values of the two objects, for memory config. |
| `gex` | file | The RNA counts object. |
| `gex_features` | file | Optional object whose var_names are the RNA features to use. |
| `gex_selected` | file | Optional RNA feature mask (var['selected']). |
| `atac` | file | The ATAC counts object, on the same cells. |
| `atac_features` | file | Optional object whose var_names are the ATAC features to use. |
| `atac_selected` | file | Optional ATAC feature mask (var['selected']). |
| `snapatac2_multispectral_args` | string | Per-item options (--gex-key, --atac-key, --n-comps, --no-weighted-by-sd, --seed); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `embedding` | file | Slim embedding, obsm['X_multispectral'] and uns['multispectral_eigenvalue']. |
| `summary` | file | The step summary. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
