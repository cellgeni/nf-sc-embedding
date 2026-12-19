# cellgeni/anndata/knnagreement

Agreement between the kNN graphs of several runs on the same cells: for each pair, the mean over cells of the fraction of neighbours the two graphs share, as a runs x runs table and heatmap. It needs no labels and no batches.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

## Usage

```groovy
include { ANNDATA_KNNAGREEMENT } from './modules/cellgeni/anndata/knnagreement'

ANNDATA_KNNAGREEMENT(channel.of(record(id: …, graphs: …, names: …, anndata_knnagreement_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `graphs` | file | Slim objects with obsp['distances'] (e.g. scanpy/neighbors' output), one per run, on the same cells (matched by name). |
| `names` | list | The runs' names, in the order of `graphs`. |
| `anndata_knnagreement_args` | string | Optional per-item options (none yet); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `table` | file | The agreement table, a run column then one column per run, in name order. |
| `figure` | file | The table as a heatmap. |
| `summary` | file | The step summary. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
