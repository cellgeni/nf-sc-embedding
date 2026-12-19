# cellgeni/report/html

A self-contained HTML report of an nf-sc-embedding results folder: the runs table, and per folder its comparison figures, scib-metrics table and figure and kNN agreement, embedded in one page.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record, and declares only the fields it uses: carry anything else around it and join its output back by `id`.

## Usage

```groovy
include { REPORT_HTML } from './modules/cellgeni/report/html'

REPORT_HTML(channel.of(record(id: …, files: …, manifest: …, runs: …, report_html_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `files` | file | The figures (PNG, SVG) and tables (CSV) the manifest lists. |
| `manifest` | string | TSV lines: unit, folder, kind (unit, figure, scib_table, scib_figure, agreement_table, agreement_figure), name, position in `files` (-1 for a unit's own line). |
| `runs` | string | Optional runs.csv text. |
| `report_html_args` | string | Optional per-item options (--title, --version); ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `report` | file | The report. |

It sends nothing to the `versions` topic: a pipeline gathers that topic's versions only once every process has
finished, and the report, which runs last, uses the standard library alone.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
