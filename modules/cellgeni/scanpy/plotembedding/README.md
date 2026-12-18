# cellgeni/scanpy/plotembedding

UMAP figures of one dataset's runs, coloured by obs columns and genes with scanpy's color argument: one comparison per colour (`plots/<colour>[.<page>].png`) and one PNG per run and colour, in a folder per colour (`plots/<colour>/<run>.png`). A gene is named by its var name (gene id) or by `var['gene_symbols']`.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

## Usage

```groovy
include { SCANPY_PLOTEMBEDDING } from './modules/cellgeni/scanpy/plotembedding'

SCANPY_PLOTEMBEDDING(channel.of(record(id: …, nnz: …, adata: …, umaps: …, names: …, scanpy_plotembedding_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `nnz` | integer | Optional number of stored values of the input's largest matrix (from cellgeni/anndata/inspect). The task does not use it; memory config can scale with it. |
| `adata` | file | Dataset object, for obs columns and genes. |
| `umaps` | file | Slim UMAP objects, one per run. |
| `names` | list | Run names, in the order of umaps. |
| `scanpy_plotembedding_args` | string | Optional per-item options (--color, obs columns or genes by id or symbol, --counts-key, --dpi, --point-size, --ncols, --max-panels); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `plots` | file | The figures: `plots/<colour>[.<page>].png`, every run side by side, and `plots/<colour>/<run>.png`. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
