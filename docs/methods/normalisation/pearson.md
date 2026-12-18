---
title: Pearson residuals
parent: Normalisation
grand_parent: Methods
nav_order: 4
redirect_from:
  - /normalisation/gex/pearson/
---

# Pearson residuals
{: .no_toc }

{: .planned }
Not in the pipeline yet. This page describes the method; it gains a route, its parameters and its PBMC10K figure
when it is implemented.

Analytic Pearson residuals model each count as negative binomial around what the cell's depth and the gene's overall
level predict, and keep how far each count is from that prediction, in units of its expected noise. Depth is
removed by the model, the variance is stabilised by the denominator, and genes are selected by the variance of their
residuals: one model does normalisation, variance stabilisation and gene selection.

{: .warning }
**The output is dense, so not recommended for large datasets.** The residual of a zero count is not zero, so the
matrix takes cells × genes × 4 bytes in float32: 100,000 cells × 36,601 genes is about 14.6 GB. Selecting genes
first limits it: 5,000 genes of the same cells take 2 GB, which is why the residuals are usually computed for the
selected genes only.

1. TOC
{:toc}

## At a glance

| Route | none yet |
|---|---|
| Input | whole-number counts |
| Tools | scanpy `experimental.pp.normalize_pearson_residuals` and `experimental.pp.highly_variable_genes(flavor="pearson_residuals")`; sctransform (Seurat) fits a regularised version |
| Output | residuals of the selected genes (dense), then PCA |

## How it works

For cell $$i$$ and gene $$g$$, with $$t_i = \sum_g x_{ig}$$ the cell's total and $$p_g = \sum_i x_{ig} / \sum_{i,h} x_{ih}$$
the gene's share of all counts:

1. **Expected count** under a model without biology: $$\mu_{ig} = t_i \, p_g$$.
2. **Pearson residual** under a negative binomial with overdispersion $$\theta$$ (100 by default, the same for every
   gene):
   $$z_{ig} = \frac{x_{ig} - \mu_{ig}}{\sqrt{\mu_{ig} + \mu_{ig}^2 / \theta}},$$
   clipped to $$[-\sqrt{n}, \sqrt{n}]$$ for $$n$$ cells, so that a single cell cannot dominate a gene.
3. **Gene selection:** the genes with the largest variance of $$z_{ig}$$ across cells. A gene expressed uniformly
   has residual variance near 1; marker genes have much more.
4. **Embedding:** PCA of the residuals of the selected genes.

sctransform fits a negative binomial regression per gene on depth and smooths its parameters across genes; the
analytic version above fixes the slope and $$\theta$$, which gives nearly the same residuals in closed form, with no
fitting.

- **Dense:** residuals of zeros are not zero, so the matrix is dense; it is computed for the selected genes only.
- **Batches:** genes can be selected within each batch and merged, as for the other flavours.

## References

- Lause, Berens & Kobak 2021, Analytic Pearson residuals for normalization of single-cell RNA-seq UMI data, *Genome
  Biology* 22:258, [doi:10.1186/s13059-021-02451-7](https://doi.org/10.1186/s13059-021-02451-7).
- Hafemeister & Satija 2019, Normalization and variance stabilization of single-cell RNA-seq data using
  regularized negative binomial regression, *Genome Biology* 20:296,
  [doi:10.1186/s13059-019-1874-1](https://doi.org/10.1186/s13059-019-1874-1).
- Ahlmann-Eltze & Huber 2023, Comparison of transformations for single-cell RNA-seq data, *Nature Methods* 20:665,
  [doi:10.1038/s41592-023-01814-1](https://doi.org/10.1038/s41592-023-01814-1).
