---
title: log1p(total)
parent: gex normalisation
grand_parent: Normalisation
nav_order: 1
---

# log1p(total)
{: .no_toc }

The `log1pnorm` step: scale each cell's counts to the same total, then take $$\log(1 + x)$$. It is scanpy's and
Seurat's default normalisation, and in benchmarks a shifted logarithm followed by PCA does as well as more elaborate
transformations. `gex:pca` runs it by default, before its [highly variable genes](../../selection/gex/hvg.md).

1. TOC
{:toc}

## At a glance

| Step | `log1pnorm` (runs sheet: `normalize: log1pnorm`) |
|---|---|
| Routes | `gex:pca` (default: `log1pnorm` → `hvg` → `pca`) |
| Input | whole-number RNA counts (`--gex_counts_key`) |
| CPU | scanpy `pp.normalize_total`, then `pp.log1p` |
| GPU | none |
| Output | the log-normalised matrix (`X`, float32), every gene or the selected ones; published in `processed/` when an embedding reads it |

## How it works

Let $$x_{ig}$$ be the counts of cell $$i$$ in gene $$g$$, and $$t_i = \sum_g x_{ig}$$ the cell's total over every
gene.

$$y_{ig} = \log\left(1 + s \, \frac{x_{ig}}{t_i}\right), \quad s = \texttt{log1pnorm\_target\_sum} = 10^4.$$

Scaling removes the cell's capture depth; the log makes the variance of a gene less dependent on its mean, so that
highly expressed genes do not dominate. $$s$$ sets the pseudocount's weight: $$10^4$$ (counts per 10,000) is scanpy's
and Seurat's default.

## In the pipeline

| Parameter | Default | |
|---|---|---|
| `log1pnorm_target_sum` | 10,000 | $$s$$, the total each cell is scaled to |
| `gex_counts_key` | `X` | where the counts are |

- **Cell totals are over every gene**, wherever the selection is. By default (`select_on: normalized`) the step
  normalises every gene and the [highly variable genes](../../selection/gex/hvg.md) are chosen from its output. With
  `select_on: counts` they are chosen first, and the step writes only those genes, with the values the whole matrix
  gives them.
- **Counts are checked:** values that are not whole numbers are refused, and `X` is never assumed to hold counts.
- **`normalize: none`** leaves the step out: the selection and PCA read the counts.
- Runs that agree on the step's parameters, and on the steps before it, share its task.

## On PBMC10K

`gex:pca` at its defaults normalises with this step: see [PCA](../../embedding/gex/factorization/pca.md), and the
comparison of gene selections on [Highly variable genes](../../selection/gex/hvg.md#on-pbmc10k).

## References

- Ahlmann-Eltze & Huber 2023, Comparison of transformations for single-cell RNA-seq data, *Nature Methods* 20:665,
  [doi:10.1038/s41592-023-01814-1](https://doi.org/10.1038/s41592-023-01814-1).
- Source: [`scanpy_log1pnorm.py`](https://github.com/cellgeni/nf-sc-embedding/blob/main/modules/cellgeni/scanpy/log1pnorm/resources/usr/bin/scanpy_log1pnorm.py).
