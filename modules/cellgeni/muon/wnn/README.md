# cellgeni/muon/wnn

WNN (weighted nearest neighbours) of a multiome dataset's RNA and ATAC embeddings (slim objects, matched by cell name, each scaled to unit length per cell) with muon on CPU: one kNN graph whose neighbours are weighted by how well each modality predicts them, and that graph's spectral embedding, obsm['X_wnn'].

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

## Usage

```groovy
include { MUON_WNN } from './modules/cellgeni/muon/wnn'

MUON_WNN(channel.of(record(id: …, gex: …, atac: …, muon_wnn_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `gex` | file | Slim object with the RNA embedding (cell names and obsm). |
| `atac` | file | Slim object with the ATAC embedding, on the same cells. |
| `muon_wnn_args` | string | Per-item options (--gex-key, --atac-key, --n-neighbors, --n-comps, --seed); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `embedding` | file | Slim embedding, obsm['X_wnn'], with obs gex_weight and atac_weight (each cell's modality weights). |
| `graph` | file | The WNN graph, obsp connectivities and distances without each cell's link to itself. |
| `summary` | file | The step summary. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
