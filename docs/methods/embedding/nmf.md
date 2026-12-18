---
title: NMF
parent: Embedding
grand_parent: Methods
nav_order: 4
redirect_from:
  - /embedding/gex/factorization/nmf/
---

# NMF
{: .no_toc }

{: .planned }
Not in the pipeline yet: route `gex:nmf`, in the phase that adds Harmony and regression. This page describes the
method; it gains its parameters, its PBMC10K figure and its differences from the original when it is implemented.

Non-negative matrix factorization writes the expression matrix as a sum of a few non-negative parts. Each part is a
gene programme (a set of genes used together, such as a cell type's markers or a cell-cycle phase), and each cell's
embedding is how much of each programme it uses. Unlike principal components, the factors add up and never cancel,
so they can be read one by one.

1. TOC
{:toc}

## At a glance

| Route | `gex:nmf` = `log1pnorm` → `hvg` → `nmf` (planned) |
|---|---|
| Input | log-normalised, unscaled expression of the highly variable genes (it must stay non-negative) |
| CPU | scikit-learn `NMF` or `MiniBatchNMF` |
| GPU | CuPy multiplicative updates (cuML has no NMF) |
| Output | `obsm['X_nmf']`, cells × $$k$$, and the programmes, $$k$$ × genes |
| Deterministic | given the seed of the initialisation |

## How it works

Given the non-negative cells × genes matrix $$X$$ and a number of factors $$k$$, NMF finds $$W \ge 0$$
(cells × $$k$$) and $$H \ge 0$$ ($$k$$ × genes) that minimise

$$\lVert X - W H \rVert_F^2 \quad \text{(or a Kullback–Leibler divergence for counts)}.$$

The problem is not convex, so it is solved by alternating updates from an initialisation (NNDSVD, or random with a
seed): Lee and Seung's multiplicative updates

$$H \leftarrow H \odot \frac{W^\top X}{W^\top W H}, \qquad W \leftarrow W \odot \frac{X H^\top}{W H H^\top}$$

keep both factors non-negative at every step; coordinate descent converges faster on a CPU. The embedding is the
rows of $$W$$, often normalised so that each cell's usages sum to 1.

- **Programmes are parts, not directions:** a cell type uses some programmes and not others, so $$W$$ is sparse
  and each factor's top genes in $$H$$ describe it.
- **No order:** the factors are not ranked by variance, and a different $$k$$ changes them all. Consensus NMF (cNMF)
  runs NMF many times and keeps the programmes that recur.
- **Scaling would break it:** centred or scaled data has negative values, so NMF takes log-normalised expression as
  it is.

## References

- Lee & Seung 1999, Learning the parts of objects by non-negative matrix factorization, *Nature* 401:788,
  [doi:10.1038/44565](https://doi.org/10.1038/44565).
- Kotliar et al. 2019, Identifying gene expression programs of cell-type identity and cellular activity with
  single-cell RNA-Seq, *eLife* 8:e43803, [doi:10.7554/eLife.43803](https://doi.org/10.7554/eLife.43803).
- Boutsidis & Gallopoulos 2008, SVD based initialization: a head start for nonnegative matrix factorization,
  *Pattern Recognition* 41:1350, [doi:10.1016/j.patcog.2007.09.010](https://doi.org/10.1016/j.patcog.2007.09.010).
