# cellgeni/scibmetrics/collect

The scib-metrics table of one dataset from its runs' scores (every metric and the unscaled aggregates) and scib-metrics' results-table figure; fails when runs were scored on different cells.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record (nf-core typed-records convention); `meta` passes through unchanged.

## Usage

```groovy
include { SCIBMETRICS_COLLECT } from './modules/cellgeni/scibmetrics/collect'

SCIBMETRICS_COLLECT(channel.of(record(id: …, meta: …, scores: …, summaries: …, scibmetrics_collect_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `scores` | file | Per-run scores from scibmetrics/benchmark. |
| `summaries` | file | Per-run summaries from scibmetrics/benchmark. |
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
