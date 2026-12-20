---
title: Accessible features
parent: Feature selection
grand_parent: Methods
nav_order: 2
redirect_from:
  - /selection/atac/accessible/
---

# Accessible features
{: .no_toc }

An ATAC object has hundreds of thousands of peaks (or millions of tiles), most of them open in a handful of cells.
The `accessible` step keeps the most accessible ones, chosen by snapATAC2's `pp.select_features`. It is the ATAC
routes' default selection.

1. TOC
{:toc}

## At a glance

| Step | `accessible` (runs sheet: `select: accessible`) |
|---|---|
| Routes | `atac:lsi` and `atac:spectral` (default: `accessible` → `tfidf` → the embedding) |
| Input | ATAC counts (`--atac_counts_key`) or, with `select_on: normalized`, the [TF-IDF](../normalisation/tfidf.md) matrix |
| CPU | snapATAC2 `pp.select_features` |
| GPU | none |
| Output | `select_on: counts`: a feature mask; `select_on: normalized`: the selected features of the TF-IDF matrix, published in `processed/` |

## How it works

1. **Count** each feature's total over every cell: its accessibility, on counts. Features without values are never
   selected.
2. **Filter** the extremes among the features with values: leave out the `accessible_filter_lower_quantile` least
   accessible (default 0.5%), which are mostly noise, and the `accessible_filter_upper_quantile` most accessible
   (default 0.5%), which are open in almost every cell (housekeeping promoters, artefacts) and so separate no cell
   types.
3. **Keep** the `accessible_n_features` most accessible of the rest (default 100,000).

snapATAC2's iterative selection (a spectral embedding, clusters, then the features most variable between them) is
not used: the selection is one pass, by accessibility.

## In the pipeline

| Parameter | Default | |
|---|---|---|
| `accessible_n_features` | 100,000 | features to keep |
| `accessible_filter_lower_quantile` | 0.005 | least accessible fraction left out |
| `accessible_filter_upper_quantile` | 0.005 | most accessible fraction left out |
| `atac_counts_key` | `X` | where the counts are: `X`, `layers/<name>` or `raw/X` |

- **Where it runs:** first by default (`select_on: counts`), where it writes a mask of the features, not a matrix, so
  it is small (every feature, `var['selected']` and `var['count']`, no cells); the TF-IDF then writes only the
  selected peaks, with the cells' totals over every peak. With `select_on: normalized` it runs after the TF-IDF of
  every peak, ranks peaks by their total TF-IDF instead of their counts, and writes the selected peaks of that matrix.
  With `normalize: none`, the embedding reads the selected peaks' counts.
- **Shared tasks:** runs that agree on the step's parameters, and on the steps before it, share its task, whatever
  route follows: LSI and the spectral embedding at their defaults read one selection.
- **Ties:** features whose totals tie at a cut-off, common with counts, are ranked by their position, later first, so
  every host keeps the same ones. snapATAC2 2.10 orders them with NumPy's default sort, which orders equal values
  differently on different CPU types: on a real dataset, an AMD and an Intel node swapped 26 of the 100,000
  selected peaks ([scverse/SnapATAC2#531](https://github.com/scverse/SnapATAC2/issues/531)).
- **To use every feature**, set `select: none`.

## References

- Zhang et al. 2024, SnapATAC2: a fast, scalable and versatile tool for analysis of single-cell omics data,
  *Nature Methods* 21:217, [doi:10.1038/s41592-023-02139-9](https://doi.org/10.1038/s41592-023-02139-9).
- Source: [`snapatac2_selectfeatures.py`](https://github.com/cellgeni/nf-sc-embedding/blob/main/modules/cellgeni/snapatac2/selectfeatures/resources/usr/bin/snapatac2_selectfeatures.py).
