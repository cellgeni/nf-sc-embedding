# cellgeni/scibmetrics/collect

The scib-metrics table of one dataset from its runs' scores (every metric and the unscaled aggregates) and scib-metrics' results-table figure; names each row by `names` (a file scored once for several runs is given once per run); fails when runs were scored on different cells.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record (nf-core typed-records convention); `meta` passes through unchanged.

## Usage

```groovy
include { SCIBMETRICS_COLLECT } from './modules/cellgeni/scibmetrics/collect'

SCIBMETRICS_COLLECT(channel.of(record(id: …, meta: …, scores: …, summaries: …, names: …, scibmetrics_collect_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `scores` | file | Per-run scores from scibmetrics/benchmark. |
| `summaries` | file | Per-run summaries from scibmetrics/benchmark. |
| `names` | list | Optional run names, in the order of scores and summaries: each file's row is named by its name, so a file given once per run sharing it gives a row per run. Without it, each file's own run column is used. |
| `scibmetrics_collect_args` | string | Optional per-item options (none yet); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `table` | file | The table. |
| `figure` | file | The results-table figure. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
