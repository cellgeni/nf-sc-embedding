---
title: Feature selection
parent: Methods
nav_order: 1
has_children: true
redirect_from:
  - /selection/
---

# Feature selection
{: .no_toc }

Most features of a count matrix vary only by sampling noise: genes expressed at a constant level, peaks open in a
handful of cells. Keeping the informative ones sharpens an embedding and makes it cheaper. A run's selection is a
step of its own, which the runs sheet's `select` names (`none` keeps every feature). It reads the counts or the
normalised matrix, as `select_on` says ([below](#before-or-after-the-normalisation)); RNA counts must be whole
numbers ([The counts](../normalisation/index.md#the-counts)).

| Method | `select:` | Routes | Status |
|---|---|---|---|
| [Highly variable genes](hvg.md): the genes that vary most for their mean | `hvg` | `gex:pca`, `gex:scvi`, `gex:scanvi` (default) | in the pipeline |
| [Accessible features](accessible.md): the most accessible peaks, after quantile filters | `accessible` | `atac:lsi`, `atac:spectral`, `atac:peakvi` (default) | in the pipeline |

1. TOC
{:toc}

## Before or after the normalisation

`select_on` places the selection in the run:

| `select_on` | The selection reads | It writes | Then |
|---|---|---|---|
| `counts` | the counts | a feature mask: every feature, with `var['selected']` and its statistics, and no cells | the [normalisation](../normalisation/index.md) writes only the selected features, with cell totals over every feature; without one, the embedding reads the selected features' counts |
| `normalized` | the normalised matrix of every feature | the selected features of that matrix | the embedding reads it |

Each route has its own default order:

| Route | Default steps | `select_on` |
|---|---|---|
| `gex:pca` | `log1pnorm` → `hvg` → `pca` | `normalized` |
| `gex:scvi`, `gex:scanvi` | `log1pnorm` → `hvg` → `scvi` (→ `scanvi`) | `normalized` |
| `gex:resolvi` | `resolvi` (every gene) | `counts` |
| `gex:scviva` | `scvi` → `scviva` (every gene) | `counts` |
| `gex:banksy` | `log1pnorm` → `banksy` (every gene) | `normalized` |
| `atac:lsi` | `accessible` → `tfidf` → `lsi` | `counts` |
| `atac:spectral` | `accessible` → `tfidf` → `spectral` | `counts` |
| `atac:peakvi` | `accessible` → `peakvi` | `counts` |

The generative models read the counts of the features the selection keeps: their `log1pnorm` only serves an `hvg`
on its values, and `atac:peakvi` has no normalisation.

The two orders are different selections when the method reads the values it is given: `accessible` ranks peaks by
their total counts, or by their total TF-IDF. `hvg`'s `seurat` and `cell_ranger` flavours measure the dispersion of
log-normalised values, so they need `select_on: normalized`; its `seurat_v3` flavours rank genes on the counts in
either place, and give the same genes and the same matrix in both orders.

## In the runs sheet

`normalize`, `select` and `select_on` are keys of a runs-sheet entry, and can be grid axes like any parameter
([Runs sheet](../../reference/runs-sheet.md#steps)):

```yaml
- route: gex:pca
  name: hvg_first
  hvg_flavor: seurat_v3
  select_on: counts                   # hvg → log1pnorm → pca
- route: atac:lsi
  name: lsi_order
  select_on: [counts, normalized]     # lsi_order-01: accessible → tfidf → lsi
                                      # lsi_order-02: tfidf → accessible → lsi
- route: atac:lsi
  name: lsi_every_peak
  select: none                        # tfidf → lsi
```

- **Without a normalisation step** (`normalize: none`), the selection reads the counts: `select_on` defaults to
  `counts`, and `normalized` is refused.
- **With `select: none`**, nothing is placed: an entry that gives `select_on` is refused.
- **Shared tasks:** runs that agree on a selection's parameters, and on the steps before it, share its task, whatever
  route follows. LSI and the spectral embedding at their defaults read one selection and one TF-IDF.

The matrix an embedding reads is published in its dataset's `processed/` folder, named after the task that wrote it
([Outputs](../../reference/outputs.md#processed-matrices)).
