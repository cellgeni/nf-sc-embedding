# cellgeni/snapatac2/selectfeatures

Selects informative ATAC features with snapATAC2 into a feature mask: every feature of the input with var['selected'] and var['count'], and no cells; with --subset, into the selected features of the input instead.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record (nf-core typed-records convention); `meta` passes through unchanged.

## Usage

```groovy
include { SNAPATAC2_SELECTFEATURES } from './modules/cellgeni/snapatac2/selectfeatures'

SNAPATAC2_SELECTFEATURES(channel.of(record(id: …, meta: …, adata: …, snapatac2_selectfeatures_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `adata` | file | ATAC object (counts, or a normalised matrix with --subset). |
| `snapatac2_selectfeatures_args` | string | Optional per-item options (--counts-key, --n-features, --filter-lower-quantile, --filter-upper-quantile, --whitelist, --blacklist, --subset); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `selected` | file | The feature mask, or with --subset the selected features of the input. |
| `summary` | file | The step summary. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
