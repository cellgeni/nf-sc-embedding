---
title: atac factorization
parent: atac embeddings
grand_parent: Embedding
nav_order: 1
has_children: true
---

# atac factorization
{: .no_toc }

Two factorizations of ATAC counts, after one shared feature selection:

| Method | What it factors | Route |
|---|---|---|
| [LSI](lsi.md) | the TF-IDF-weighted counts (truncated SVD) | `atac:lsi` = `selectfeatures` → `lsi` |
| [Spectral (atac)](spectral.md) | a cosine-similarity graph of the IDF-weighted cells (eigenvectors) | `atac:spectral` = `selectfeatures` → `spectral` |

1. TOC
{:toc}

## Feature selection

An ATAC object has hundreds of thousands of peaks (or millions of tiles), most of them open in a handful of cells.
Both routes use the most accessible ones, chosen by snapATAC2's `pp.select_features`:

1. **Count** each feature's accessibility: its total counts over every cell. Features without counts are never
   selected.
2. **Filter** the extremes among the features with counts: leave out the `select_filter_lower_quantile` least
   accessible (default 0.5%), which are mostly noise, and the `select_filter_upper_quantile` most accessible
   (default 0.5%), which are open in almost every cell (housekeeping promoters, artefacts) and so separate no cell
   types.
3. **Keep** the `select_n_features` most accessible of the rest (default 100,000).

| Parameter | Default | |
|---|---|---|
| `select_n_features` | 100,000 | features to keep |
| `select_filter_lower_quantile` | 0.005 | least accessible fraction left out |
| `select_filter_upper_quantile` | 0.005 | most accessible fraction left out |
| `atac_counts_key` | `X` | where the counts are: `X`, `layers/<name>` or `raw/X` |

The step writes a mask of the features, not a matrix, so it is small; LSI and the spectral embedding read the counts
again and keep the masked features. Runs whose `select_*` values agree share one selection task, whatever route
follows. snapATAC2's iterative selection (a spectral embedding, clusters, then the features most variable between
them) is not used: the selection is one pass, by accessibility.

To use every feature with counts, set both quantiles to 0 and `select_n_features` at least to the number of
features.

## On PBMC10K

The three ATAC runs side by side: LSI with its first component kept and dropped, and the spectral embedding, all on
the same 100,000 peaks.

{% include pbmc10k.md modality="atac" runs="lsi,lsi_drop_first,spectral" compare=true %}

From accessibility alone, all three separate what the RNA separates: B cells, the myeloid cells (classical and
non-classical monocytes, DC2, pDC), NK cells and the T cells. Within the T cells, the cytotoxic subsets (naive
cytotoxic, MAIT, effector memory) and the helper subsets fall to different sides of one group. The spectral
embedding kept 44 of its 50 eigenvectors: the others had negative eigenvalues.

## References

- Zhang et al. 2024, SnapATAC2: a fast, scalable and versatile tool for analysis of single-cell omics data,
  *Nature Methods* 21:217, [doi:10.1038/s41592-023-02139-9](https://doi.org/10.1038/s41592-023-02139-9).
- Source: [`snapatac2_selectfeatures.py`](https://github.com/cellgeni/nf-sc-embedding/blob/main/modules/cellgeni/snapatac2/selectfeatures/resources/usr/bin/snapatac2_selectfeatures.py).
