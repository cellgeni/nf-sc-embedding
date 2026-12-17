# cellgeni/scibmetrics/benchmark

scib-metrics scores of one embedding against a dataset's batch and label columns, matched by cell name; pcr_comparison against a baseline embedding in a pass of its own. Only the cells with a label are scored; when no cell has one, every cell gets the label-free metrics (iLISI, kBET over all cells, pcr_comparison). jax runs on the GPU when the task has an accelerator and fails rather than fall back to the CPU.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record (nf-core typed-records convention); `meta` passes through unchanged.

## Usage

```groovy
include { SCIBMETRICS_BENCHMARK } from './modules/cellgeni/scibmetrics/benchmark'

SCIBMETRICS_BENCHMARK(channel.of(record(id: …, meta: …, adata: …, embedding: …, embedding_key: …, baseline: …, baseline_key: …, name: …, scibmetrics_benchmark_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `adata` | file | Dataset object; only obs is read. |
| `embedding` | file | The run's slim embedding. |
| `embedding_key` | string | obsm key of the embedding (default: the first one). |
| `baseline` | file | Optional slim unintegrated embedding of the same cells, for pcr_comparison. |
| `baseline_key` | string | obsm key of the baseline (default: the first one). |
| `name` | string | Run name, as it appears in the scores. |
| `scibmetrics_benchmark_args` | string | Optional per-item options (--batch-key and --label-key (required), --fraction, --seed, --neighbors, --n-jobs); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `scores` | file | Long-format scores (run, metric, type, value). |
| `summary` | file | Cells scored (with their digest), timings and the jax backend. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
