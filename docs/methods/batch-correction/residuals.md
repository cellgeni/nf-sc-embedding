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

Residual regression removes known sources of unwanted variation from each gene before the embedding: it fits each
gene's expression as a linear function of covariates (total counts, mitochondrial fraction, cell-cycle scores, a
batch), and keeps what the fit does not explain. It is scanpy's `pp.regress_out` and Seurat's `vars.to.regress`.

1. TOC
{:toc}

## At a glance

| Route | `gex:pca` with `regress`: `log1pnorm` → `hvg` → `regress` → `pca` |
|---|---|
| Input | log-normalised expression of the highly variable genes, and obs covariates (the runs sheet's `regress`) |
| CPU | scanpy 1.12 `pp.regress_out` |
| GPU | rapids-singlecell 0.18 `pp.regress_out` |
| Output | the PCA of the residuals, `X_<run>` |

## How it works

For gene $$g$$, with $$y_g$$ its log-normalised expression over the $$n$$ cells and $$C$$ the $$n \times (q + 1)$$
matrix of an intercept and $$q$$ covariates:

1. **Least squares:** $$\hat\beta_g = (C^\top C)^{-1} C^\top y_g$$.
2. **Residuals:** $$r_g = y_g - C \hat\beta_g$$. With the intercept in $$C$$, each gene's residuals have mean 0;
   the PCA centres genes anyway.
3. **PCA** of the residuals, after scaling each gene to unit variance (clipped at 10) if asked (`pca_scale`).

A categorical covariate (a batch) enters as indicator columns, which removes each batch's mean per gene.

- **What it assumes:** the covariate's effect is the same linear shift in every cell type. A batch effect that
  differs between cell types, or a batch whose cell-type composition differs from the others, is corrected wrongly:
  the regression removes real differences along with the technical ones. Harmony and scVI learn corrections per
  cluster or per latent position instead.
- **When it fits:** continuous technical covariates (depth, mitochondrial fraction) and nuisance biology
  (cell-cycle scores) that act on all cells alike.
- **Cost:** one regression per gene, and the result is dense; it runs on the highly variable genes only, and the GPU
  helps most here.

## In the pipeline

The regression is a step between the selection and the PCA, which a `gex:pca` entry asks for with `regress`, naming
the obs columns to regress out:

```yaml
- route: gex:pca
  regress: total_counts,n_genes_by_counts     # pca_regress: log1pnorm → hvg → regress → pca
- route: gex:pca
  name: pca_depth
  regress: [none, total_counts]               # pca_depth-01 plain, pca_depth-02 regressed
```

- **Covariates** are the dataset's obs columns. `total_counts` and `n_genes_by_counts` are computed from the counts
  (`gex_counts_key`) when the obs has no such column; other columns must be there, with a value for every cell.
- **Several covariates must all be numeric.** One categorical column alone (a batch) is allowed, and regresses out
  each category's mean per gene: the assumptions above apply in full.
- **What it reads** is the matrix the PCA would have read: the normalised highly variable genes, or the counts with
  `normalize: none`. The residuals are dense, float32, cells × selected genes; they are the run's processed matrix
  (`processed/tasks/regress[-NN].h5ad`).
- **Engines:** `regress_engine` (default `--engine`; `auto` puts it on the CPU). scanpy solves numeric covariates
  for every gene in one least-squares fit, but fits a categorical one gene by gene with statsmodels, which is much
  slower on large datasets; rapids-singlecell solves both kinds for all genes at once on the GPU.

{: .warning }
The residuals are dense: cells × selected genes × 4 bytes (100,000 cells × 5,000 genes ≈ 2 GB), plus the counts the
covariates are computed from. Regress the highly variable genes, never every gene.

## On the PBMC pair

The PBMC pair ([Harmony](harmony.md#on-the-pbmc-pair) describes it): `pca` is the PCA at the pipeline's defaults;
`pca_regress` and `pca_regress_gpu` regress depth (`total_counts` and `n_genes_by_counts`) out of each gene first, on
the CPU and on the GPU; `pca_regress_sample` regresses the sample, a batch column, as one categorical covariate.

{% include pbmc_pair.md runs="pca,pca_regress,pca_regress_gpu,pca_regress_sample" %}

Regressing out depth changes little here: the scores move by 0.01 at most, and the graph keeps 69% of the plain
PCA's neighbours, so depth was not what shaped the PCA. The two engines give the same graph. Regressing out the
sample removes each gene's mean difference between the two samples, so the sample explains none of the principal
components any more (PCR comparison 1.0), yet the cells mix far less than with
[Harmony](harmony.md#on-the-pbmc-pair) (iLISI 0.12 against 0.47): the T cells mix in part, but the monocytes still
split by sample. The samples differ in a way that depends on the cell type, and one shift per gene, shared by every
cell, cannot remove that.

## References

- Wolf, Angerer & Theis 2018, SCANPY: large-scale single-cell gene expression data analysis, *Genome Biology* 19:15,
  [doi:10.1186/s13059-017-1382-0](https://doi.org/10.1186/s13059-017-1382-0).
- Satija, Farrell, Gennert, Schier & Regev 2015, Spatial reconstruction of single-cell gene expression data,
  *Nature Biotechnology* 33:495, [doi:10.1038/nbt.3192](https://doi.org/10.1038/nbt.3192).
- Büttner, Miao, Wolf, Teichmann & Theis 2019, A test metric for assessing single-cell RNA-seq batch correction,
  *Nature Methods* 16:43, [doi:10.1038/s41592-018-0254-1](https://doi.org/10.1038/s41592-018-0254-1).
