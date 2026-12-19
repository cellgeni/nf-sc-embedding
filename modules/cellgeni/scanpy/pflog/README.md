# cellgeni/scanpy/pflog

Computes PFlog, the shifted centred log-ratio of the counts (scanpy 1.13's pp.normalize_shifted_clr), into a normalised object (X dense float32, the cell names and the genes, no counts). The overdispersion alpha, given or estimated, and each cell's centre are over every gene; with a feature mask, only the selected genes are written. Every value is stored: the output takes cells x genes x 4 bytes. CPU only.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

## Usage

```groovy
include { SCANPY_PFLOG } from './modules/cellgeni/scanpy/pflog'

SCANPY_PFLOG(channel.of(record(id: …, nnz: …, adata: …, selected: …, scanpy_pflog_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `nnz` | integer | Optional number of stored values of the input's largest matrix (from cellgeni/anndata/inspect). The task does not use it; memory config can scale with it. |
| `adata` | file | RNA object with whole-number counts. |
| `selected` | file | Optional feature mask (var['selected'], e.g. from scanpy/hvg), matched by name. Only the selected genes are written; alpha and each cell's centre stay over every gene. |
| `scanpy_pflog_args` | string | Optional per-item options (--counts-key, --alpha); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `normalized` | file | The normalised object, X dense float32. |
| `summary` | file | The step summary. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
