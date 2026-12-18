# cellgeni/atac/tfidf

TF-IDF of ATAC counts with muon's formula, into a normalised object (X the TF-IDF, the cell names and the features, no counts). Cell totals are over every feature; with a feature mask, only the selected features are written. CPU only.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

## Usage

```groovy
include { ATAC_TFIDF } from './modules/cellgeni/atac/tfidf'

ATAC_TFIDF(channel.of(record(id: …, nnz: …, adata: …, selected: …, atac_tfidf_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `nnz` | integer | Optional number of stored values of the input's largest matrix (from cellgeni/anndata/inspect). The task does not use it; memory config can scale with it. |
| `adata` | file | ATAC object. |
| `selected` | file | Optional feature mask (var['selected'], e.g. from snapatac2/selectfeatures), matched by name. Only the selected features are written; cell totals stay over every feature. |
| `atac_tfidf_args` | string | Optional per-item options (--counts-key, --scale-factor); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `normalized` | file | The normalised object. |
| `summary` | file | The step summary. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
