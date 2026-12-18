---
title: Harmony
parent: Batch correction
grand_parent: Methods
nav_order: 1
redirect_from:
  - /batch-correction/gex/harmony/
---

# Harmony
{: .no_toc }

{: .planned }
Not in the pipeline yet: `+harmony` after a reduction (`gex:pca+harmony`, and `atac:lsi+harmony` for ATAC), in the
phase that adds NMF and regression. This page describes the method; it gains its parameters, a figure and scib
scores when it is implemented.

Harmony corrects an embedding, not the expression. It clusters the cells softly in PCA space while pushing every
cluster to hold all batches, then moves each cell by a batch-specific offset learnt within its clusters. It repeats
the two steps until the clusters stop changing. Fast, it scales to millions of cells, and its output has the size of
its input.

1. TOC
{:toc}

## At a glance

| Route | `gex:pca+harmony` (planned): `log1pnorm` → `hvg` → `pca` → `harmony` |
|---|---|
| Input | an embedding (the PCA) and the batch column |
| CPU | harmonypy (or harmony-pytorch) |
| GPU | rapids-singlecell `pp.harmony_integrate` |
| Output | `obsm['X_pca_harmony']`, the same size as the PCA |

## How it works

Let $$z_i$$ be cell $$i$$'s PCA coordinates, scaled to unit length, $$\phi_i$$ the indicator of its batch, and
$$K$$ the number of clusters.

1. **Soft clustering with diversity.** Each cell gets a probability $$R_{ki}$$ of belonging to cluster $$k$$, with
   centroids $$y_k$$, minimising

   $$\sum_{i,k} R_{ki} \lVert z_i - y_k \rVert^2 + \sigma \sum_{i,k} R_{ki} \log R_{ki} + \sigma \theta \sum_{i,k} R_{ki} \, \phi_i^\top \log\frac{O_k + 1}{E_k + 1},$$

   where $$O_k$$ and $$E_k$$ are the observed and expected (from the batches' sizes) numbers of cells of each batch
   in cluster $$k$$. The entropy term (weight $$\sigma$$) keeps the assignments soft; the diversity term (weight
   $$\theta$$) penalises clusters dominated by one batch.
2. **Correction.** In each cluster, a ridge regression of the cells' positions on their batch,
   $$z_i \approx \beta_{k,0} + \sum_b \beta_{k,b} \phi_{ib}$$, estimates each batch's offset. Each cell is moved by
   its clusters' offsets, weighted by $$R_{ki}$$:
   $$\hat z_i = z_i - \sum_k R_{ki} \sum_b \beta_{k,b} \phi_{ib}.$$
3. **Repeat** from the corrected positions until the objective converges.

Because the offsets are learnt per cluster, Harmony corrects batch effects that differ between cell types, which a
single global shift cannot. Because it only moves cells, it cannot create structure the PCA did not have.

**Parameters that matter:** $$\theta$$ (diversity, default 2: higher mixes harder and risks merging cell types that
exist in one batch only), $$\sigma$$ (default 0.1), the number of clusters, and the PCA it starts from.

## References

- Korsunsky et al. 2019, Fast, sensitive and accurate integration of single-cell data with Harmony, *Nature
  Methods* 16:1289, [doi:10.1038/s41592-019-0619-0](https://doi.org/10.1038/s41592-019-0619-0).
- Luecken et al. 2022, Benchmarking atlas-level data integration in single-cell genomics, *Nature Methods* 19:41,
  [doi:10.1038/s41592-021-01336-8](https://doi.org/10.1038/s41592-021-01336-8).
