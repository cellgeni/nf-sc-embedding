---
title: Residual regression
parent: Batch correction
grand_parent: Methods
nav_order: 2
redirect_from:
  - /batch-correction/gex/residuals/
---

# Residual regression
{: .no_toc }

{: .planned }
Not in the pipeline yet: route `gex:pca_regress`, in the phase that adds Harmony and NMF. This page describes the
method; it gains its parameters, a figure and scib scores when it is implemented.

Residual regression removes known sources of unwanted variation from each gene before the embedding: it fits each
gene's expression as a linear function of covariates (total counts, mitochondrial fraction, cell-cycle scores, a
batch), and keeps what the fit does not explain. It is scanpy's `pp.regress_out` and Seurat's `vars.to.regress`.

1. TOC
{:toc}

## At a glance

| Route | `gex:pca_regress` (planned): normalise → log1p → HVG → `regress_out` → scale → PCA |
|---|---|
| Input | log-normalised expression of the highly variable genes, and obs covariates (`--regress_keys`) |
| CPU | scanpy `pp.regress_out` |
| GPU | rapids-singlecell `pp.regress_out`, where the GPU gains most |
| Output | `obsm['X_pca']` of the residuals |

## How it works

For gene $$g$$, with $$y_g$$ its log-normalised expression over the $$n$$ cells and $$C$$ the $$n \times (q + 1)$$
matrix of an intercept and $$q$$ covariates:

1. **Least squares:** $$\hat\beta_g = (C^\top C)^{-1} C^\top y_g$$.
2. **Residuals:** $$r_g = y_g - C \hat\beta_g$$, plus the gene's mean, so that each gene keeps its level.
3. **Scale and PCA:** each gene is scaled to unit variance (clipped at 10) and the PCA is computed on the residuals.

A categorical covariate (a batch) enters as indicator columns, which removes each batch's mean per gene.

- **What it assumes:** the covariate's effect is the same linear shift in every cell type. A batch effect that
  differs between cell types, or a batch whose cell-type composition differs from the others, is corrected wrongly:
  the regression removes real differences along with the technical ones. Harmony and scVI learn corrections per
  cluster or per latent position instead.
- **When it fits:** continuous technical covariates (depth, mitochondrial fraction) and nuisance biology
  (cell-cycle scores) that act on all cells alike.
- **Cost:** one regression per gene, and the result is dense; it runs on the highly variable genes only, and the GPU
  helps most here.

## References

- Wolf, Angerer & Theis 2018, SCANPY: large-scale single-cell gene expression data analysis, *Genome Biology* 19:15,
  [doi:10.1186/s13059-017-1382-0](https://doi.org/10.1186/s13059-017-1382-0).
- Satija, Farrell, Gennert, Schier & Regev 2015, Spatial reconstruction of single-cell gene expression data,
  *Nature Biotechnology* 33:495, [doi:10.1038/nbt.3192](https://doi.org/10.1038/nbt.3192).
- Büttner, Miao, Wolf, Teichmann & Theis 2019, A test metric for assessing single-cell RNA-seq batch correction,
  *Nature Methods* 16:43, [doi:10.1038/s41592-018-0254-1](https://doi.org/10.1038/s41592-018-0254-1).
