---
title: atac factorization
parent: atac embeddings
grand_parent: Embedding
nav_order: 1
has_children: true
---

# atac factorization
{: .no_toc }

Two factorizations of ATAC data. Both read the matrix the steps before them write: by default the
[TF-IDF](../../../normalisation/atac/tfidf.md) of the [most accessible peaks](../../../selection/atac/accessible.md),
which they share.

| Method | What it factors | Route (default steps) |
|---|---|---|
| [LSI](lsi.md) | the matrix (truncated SVD) | `atac:lsi` = `accessible` → `tfidf` → `lsi` |
| [Spectral (atac)](spectral.md) | the cosine-similarity graph of its rows (eigenvectors) | `atac:spectral` = `accessible` → `tfidf` → `spectral` |

1. TOC
{:toc}

## Shared steps

LSI and the spectral embedding at their defaults read the same selection and the same TF-IDF, so a runs sheet with
both runs those steps once per dataset. The runs sheet's `normalize`, `select` and `select_on` change them per run
([Feature selection](../../../selection/index.md#before-or-after-the-normalisation)): `select_on: normalized` selects
peaks by their total TF-IDF, `select: none` keeps every peak, and `normalize: none` embeds the counts.

## On PBMC10K

The three ATAC runs side by side: LSI with its first component kept and dropped, and the spectral embedding, all of
the same TF-IDF of the same 100,000 peaks.

<!-- PBMC10K: rerun (the spectral embedding now embeds the TF-IDF: its figure, component count and the sentence below change) -->

{% include pbmc10k.md modality="atac" runs="lsi,lsi_drop_first,spectral" compare=true %}

From accessibility alone, all three separate what the RNA separates: B cells, the myeloid cells (classical and
non-classical monocytes, DC2, pDC), NK cells and the T cells. Within the T cells, the cytotoxic subsets (naive
cytotoxic, MAIT, effector memory) and the helper subsets fall to different sides of one group. The spectral
embedding kept 44 of its 50 eigenvectors: the others had negative eigenvalues.
<!-- PBMC10K: rerun (44 came from the IDF-weighted counts) -->

## References

- Zhang et al. 2024, SnapATAC2: a fast, scalable and versatile tool for analysis of single-cell omics data,
  *Nature Methods* 21:217, [doi:10.1038/s41592-023-02139-9](https://doi.org/10.1038/s41592-023-02139-9).
