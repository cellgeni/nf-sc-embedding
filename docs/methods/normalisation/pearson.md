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

Analytic Pearson residuals model each count as negative binomial around what the cell's depth and the gene's overall
level predict, and keep how far each count is from that prediction, in units of its expected noise. Depth is
removed by the model, the variance is stabilised by the denominator, and genes are selected by the variance of their
residuals: one model does normalisation, variance stabilisation and gene selection.

{: .warning }
**The output is dense, so not recommended for large datasets.** The residual of a zero count is not zero, so the
matrix takes cells × genes × 4 bytes in float32: 100,000 cells × 36,601 genes is about 14.6 GB. Selecting genes
first limits it: 5,000 genes of the same cells take 2 GB, which is why the pipeline selects on the counts before this
step and writes the residuals of the selected genes only.

1. TOC
{:toc}

## At a glance

| Step | `pearson_residuals` (runs sheet: `normalize: pearson_residuals`) |
|---|---|
| Routes | `gex:pca`, `gex:banksy` (not a default) |
| Input | whole-number RNA counts (`--gex_counts_key`), and the selection on them (`select_on: counts`) |
| CPU | scanpy's `experimental.pp.normalize_pearson_residuals`, computed by the module's script; the genes by `experimental.pp.highly_variable_genes(flavor="pearson_residuals")` (`hvg_flavor: pearson_residuals`) |
| GPU | none |
| Output | the residuals of the selected genes (`X`, dense float32); published in `processed/` when an embedding reads it |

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

## In the pipeline

| Parameter | Default | |
|---|---|---|
| `pearson_residuals_theta` | 100 | $$\theta$$, the overdispersion shared by every gene |
| `pearson_residuals_clip` | unset: $$\sqrt{n}$$ | residuals are clipped to $$[-c, c]$$ |
| `gex_counts_key` | `X` | where the counts are |

```yaml
- route: gex:pca
  name: pca_pearson
  normalize: pearson_residuals
  hvg_flavor: pearson_residuals
```

- **The selection comes first,** on the counts: `select_on` defaults to `counts` for this step, and `select_on:
  normalized` is refused, since selecting on the residuals would need every gene's dense residuals. The selection's
  flavour must read counts: `pearson_residuals` (the method's own: the genes whose residuals vary most),
  `seurat_v3` or `seurat_v3_paper`. The default `seurat` is refused, with a message that says so. `select: none`
  keeps every gene, densely.
- **Totals are over every gene,** wherever the selection is: $$t_i$$, $$p_g$$ and the grand total come from the whole
  count matrix, and the step writes the selected genes' residuals with the values the whole matrix gives them.
  scanpy's `recipe_pearson_residuals` computes them on the selected genes alone, whose totals differ; the pipeline
  keeps the depth of every gene, as [log1p(total)](log1p.md) does. A gene or cell without counts gets residuals of 0.
- **The script computes scanpy's formula itself,** a block of cells at a time, so that only the written genes are
  stored densely; its tests check it against scanpy's function on the whole matrix.
- **Counts are checked:** values that are not whole numbers are refused.
- **The generative models read the counts,** so a `gex:scvi` or `gex:scanvi` run with this step is refused: they use
  a normalisation only to select genes on its values, which this step cannot serve.
- **PCA reads the residuals as they are:** they are centred and on a common scale already, so a
  [scaling](../batch-correction/scaling.md) step is not needed. A
  [residual regression](../batch-correction/residuals.md) can follow it.
- Runs that agree on the step's parameters, and on the steps before it, share its task.

The PBMC10K figure comes with the next documentation run.

## References

- Lause, Berens & Kobak 2021, Analytic Pearson residuals for normalization of single-cell RNA-seq UMI data, *Genome
  Biology* 22:258, [doi:10.1186/s13059-021-02451-7](https://doi.org/10.1186/s13059-021-02451-7).
- Hafemeister & Satija 2019, Normalization and variance stabilization of single-cell RNA-seq data using
  regularized negative binomial regression, *Genome Biology* 20:296,
  [doi:10.1186/s13059-019-1874-1](https://doi.org/10.1186/s13059-019-1874-1).
- Ahlmann-Eltze & Huber 2023, Comparison of transformations for single-cell RNA-seq data, *Nature Methods* 20:665,
  [doi:10.1038/s41592-023-01814-1](https://doi.org/10.1038/s41592-023-01814-1).
