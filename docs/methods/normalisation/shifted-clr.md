---
title: Shifted CLR
parent: Normalisation
grand_parent: Methods
nav_order: 3
redirect_from:
  - /normalisation/gex/clr/
---

# Shifted CLR
{: .no_toc }

{: .planned }
Not in the pipeline yet. This page describes the method; it gains a route, its parameters and its PBMC10K figure
when it is implemented.

The shifted centred log-ratio (PFlog) takes the log of each count plus a pseudocount, and centres each cell's values
on their mean. The pseudocount is not a fixed 1 but $$1/(4\alpha)$$, set by how overdispersed the counts are, which
makes the log stabilise the variance; the centring removes the cell's depth. Booeshaghi et al. show that it
stabilises the variance, does not depend on depth and keeps the order of a cell's counts. scanpy has it from version
1.13.

{: .warning }
**The output is dense, so not recommended for large datasets.** The centring turns every zero into a non-zero value,
so the matrix takes cells × genes × 4 bytes in float32: 100,000 cells × 36,601 genes is about 14.6 GB, and twice
that in float64, which scanpy uses when the counts are stored as integers. Selecting genes first limits it: 5,000
highly variable genes of the same cells take 2 GB.

1. TOC
{:toc}

## At a glance

| Route | none yet |
|---|---|
| Input | whole-number counts |
| Tools | scanpy ≥ 1.13 [`pp.normalize_shifted_clr`](https://scanpy.readthedocs.io/en/stable/api/generated/scanpy.pp.normalize_shifted_clr.html); the pipeline's scanpy image has 1.12.6, so implementing it starts with an image update |
| Output | dense shifted-CLR values of every gene given, for PCA |

## How it works

For cell $$i$$ with counts $$x_{ig}$$ over $$D$$ genes, and $$\alpha$$ the negative binomial overdispersion of the
counts ($$\mathrm{Var} = \mu + \alpha \mu^2$$):

$$T(x)_{ig} = \log(1 + 4 \alpha x_{ig}) - \frac{1}{D} \sum_{h=1}^{D} \log(1 + 4 \alpha x_{ih}).$$

The constant $$\log 4\alpha$$ cancels in the centring, so this is the centred log of $$x_{ig} + 1/(4\alpha)$$: the
classic CLR with a pseudocount of $$1/(4\alpha)$$ instead of 1.

- **The pseudocount:** $$\log(x + 1/(4\alpha))$$ is close to the variance-stabilising transformation of a negative
  binomial count (Ahlmann-Eltze & Huber), so genes weigh by their variation rather than by their level. A pseudocount
  of 1 is that choice only for $$\alpha = 1/4$$.
- **Estimating $$\alpha$$:** without a value, scanpy fits $$\mathrm{Var}_g = \mu_g + \alpha \mu_g^2$$ across genes by
  least squares, from each gene's mean and variance over cells:
  $$\alpha = \sum_g (\mathrm{Var}_g - \mu_g) \mu_g^2 / \sum_g \mu_g^4$$. It refuses counts whose estimate is not
  positive (underdispersed data).
- **The centring:** subtracting the cell's mean log divides by the geometric mean of its shifted counts, a scale that
  removes depth as total-count scaling does but is less moved by a few highly expressed genes. A cell's values sum
  to zero.
- **Order kept:** the log rises with the count and the centring is the same for all of a cell's genes, so they keep
  their order within the cell, unlike the residuals of a regression (sctransform).

## References

- Booeshaghi, Hallgrímsdóttir, Gálvez-Merchán & Pachter 2026, Normalization for sampled count data, *bioRxiv*,
  [doi:10.1101/2022.05.06.490859](https://doi.org/10.1101/2022.05.06.490859).
- Ahlmann-Eltze & Huber 2023, Comparison of transformations for single-cell RNA-seq data, *Nature Methods* 20:665,
  [doi:10.1038/s41592-023-01814-1](https://doi.org/10.1038/s41592-023-01814-1).
- Aitchison 1982, The statistical analysis of compositional data, *Journal of the Royal Statistical Society B* 44:139,
  [doi:10.1111/j.2517-6161.1982.tb01195.x](https://doi.org/10.1111/j.2517-6161.1982.tb01195.x).
