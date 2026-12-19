# cellgeni/mofapy2/mofa

MOFA+ factor model of a multiome dataset's RNA and ATAC matrices (same cells, matched by name) with mofapy2 through muon on CPU; its factors are one embedding of both, obsm['X_mofa'], and its summary gives the variance each factor explains in each modality.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

## Usage

```groovy
include { MOFAPY2_MOFA } from './modules/cellgeni/mofapy2/mofa'

MOFAPY2_MOFA(channel.of(record(id: …, nnz: …, gex: …, gex_selected: …, atac: …, atac_selected: …, mofapy2_mofa_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `nnz` | integer | Optional stored values of the two matrices, for memory config. |
| `gex` | file | The RNA matrix (normally the normalised, selected genes). |
| `gex_selected` | file | Optional feature mask of gex (var['selected']). |
| `atac` | file | The ATAC matrix (normally the normalised, selected peaks), on the same cells. |
| `atac_selected` | file | Optional feature mask of atac (var['selected']). |
| `mofapy2_mofa_args` | string | Per-item options (--gex-key, --atac-key, --n-factors, --seed); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `embedding` | file | Slim embedding, obsm['X_mofa'] (one column per factor). |
| `summary` | file | The step summary, with the variance each factor explains in each modality. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
