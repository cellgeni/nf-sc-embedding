---
title: Scaling
parent: Batch correction
grand_parent: Methods
nav_order: 3
---

# Scaling
{: .no_toc }

Scaling puts every gene on the same footing before the PCA: each gene's values are centred and divided by their
spread, so a gene with a large variance no longer outweighs the others. Done within each batch, it also removes each
batch's location and spread per gene, the location-and-scale model of ComBat without its empirical Bayes shrinkage,
and Seurat's `ScaleData(split.by = )`. The pipeline offers z-scores and a robust variant, (x − median) / MAD.

1. TOC
{:toc}

## At a glance

| Route | `gex:pca` with `scale`: `log1pnorm` → `hvg` → [`regress` →] `scale` → `pca` |
|---|---|
| Input | log-normalised expression of the highly variable genes (or their residuals), and optionally a batch column (`scale_by`) |
| CPU | scanpy 1.12 `pp.scale` (`zscore`, once per batch with `mask_obs`); NumPy (`robust`) |
| GPU | none: the step is cheap next to the PCA |
| Output | the PCA of the scaled values, `X_<run>` |

## How it works

For gene $$g$$ and the cells $$i$$ of one group (every cell, or one batch of `scale_by`):

- **`zscore`:** $$z_{ig} = (x_{ig} - \bar x_g) / s_g$$, with $$\bar x_g$$ the gene's mean and $$s_g$$ its sample
  standard deviation in the group.
- **`robust`:** $$z_{ig} = (x_{ig} - m_g) / (1.4826 \cdot \mathrm{MAD}_g)$$, with $$m_g$$ the gene's median in the
  group and $$\mathrm{MAD}_g = \mathrm{median}_i \lvert x_{ig} - m_g \rvert$$. The factor 1.4826 makes the MAD equal to
  the standard deviation for normally distributed values, so both methods give values on the same scale, and the same
  clip means the same thing. A few extreme cells move the median and the MAD far less than the mean and the standard
  deviation.
- **Clipping:** both clip the result to $$[-c, c]$$ with $$c$$ = `scale_max_value` (10), so a few cells with extreme
  values cannot dominate a component.
- **Edge cases:** a gene that is constant in a group becomes 0 there. A gene whose MAD is 0 in a group (half its
  values or more are one value) is divided by its standard deviation there instead; the step's summary counts those
  genes per group (`sd_fallback`).

**Within batches.** With `scale_by: sample`, each sample is scaled on its own: every gene then has mean 0 (or median
0) and spread 1 in every sample. That removes what a per-gene shift and a per-gene stretch can explain, which is more
than the [residual regression](residuals.md) of the same column, a shift only. Both assume the batch acts on every
cell type alike: a batch whose cell-type composition differs from the others is over-corrected, since the
differences in composition move each batch's mean and spread too.

{: .note }
After `log1pnorm`, most genes are zero in more than half the cells, so their MAD is 0 and `robust` divides them by
their standard deviation: it then differs from `zscore` only by centring on the median. On the PBMC pair's 5,000
highly variable genes, 4,973 (PBMC10K) and 4,966 (the sorted sample) were zero in at least half the cells. The robust
spread matters after a transform without exact zeros: a residual regression, Pearson residuals or Shifted CLR.

## In the pipeline

The scaling is a step just before the PCA, after the regression if the run has one, which a `gex:pca` entry asks for
with `scale`:

```yaml
- route: gex:pca
  scale: zscore                       # pca_scale: log1pnorm → hvg → scale → pca
- route: gex:pca
  name: pca_scaled_by_sample
  scale: [zscore, robust]             # -01 z-scores, -02 robust scores, within each sample
  scale_by: sample
```

| Parameter | Default | |
|---|---|---|
| `scale` | `none` | `zscore`, `robust` or `none` (runs sheet only) |
| `scale_by` | all cells | an obs column whose groups are scaled separately; every cell needs a value, and a group needs 2 cells |
| `scale_max_value` | 10 | the clip |

- **What it reads** is the matrix the PCA would have read: the normalised highly variable genes, their residuals, or
  the counts with `normalize: none`. The scaled values are dense, float32, cells × selected genes; they are the run's
  processed matrix (`processed/tasks/scale[-NN].h5ad`).
- **Runs share the scaling** when they agree on it and on every step before it, as with any step.
- **Before 0.6.0,** `pca_scale: true` z-scored every gene inside the PCA task, across all cells; `scale: zscore` does
  the same as a step of its own.

{: .warning }
The scaled values are dense: cells × selected genes × 4 bytes (100,000 cells × 5,000 genes ≈ 2 GB). Scale the highly
variable genes, never every gene.

## References

- Johnson, Li & Rabinovic 2007, Adjusting batch effects in microarray expression data using empirical Bayes methods,
  *Biostatistics* 8:118, [doi:10.1093/biostatistics/kxj037](https://doi.org/10.1093/biostatistics/kxj037).
- Rousseeuw & Croux 1993, Alternatives to the median absolute deviation, *Journal of the American Statistical
  Association* 88:1273, [doi:10.1080/01621459.1993.10476408](https://doi.org/10.1080/01621459.1993.10476408).
- Satija, Farrell, Gennert, Schier & Regev 2015, Spatial reconstruction of single-cell gene expression data,
  *Nature Biotechnology* 33:495, [doi:10.1038/nbt.3192](https://doi.org/10.1038/nbt.3192).
- Wolf, Angerer & Theis 2018, SCANPY: large-scale single-cell gene expression data analysis, *Genome Biology* 19:15,
  [doi:10.1186/s13059-017-1382-0](https://doi.org/10.1186/s13059-017-1382-0).
