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

Harmony corrects an embedding, not the expression. It clusters the cells softly in PCA space while pushing every
cluster to hold all batches, then moves each cell by a batch-specific offset learnt within its clusters. It repeats
the two steps until the clusters stop changing. Fast, it scales to millions of cells, and its output has the size of
its input.

1. TOC
{:toc}

## At a glance

| Route | `gex:pca` (`log1pnorm` → `hvg` → `pca` → `harmony`), `gex:banksy`, `atac:lsi` and `atac:spectral`, with `integrate: harmony`; the generative models refuse it (they correct for batches themselves) |
|---|---|
| Input | the run's embedding and the batch column (`harmony_batch_key`, default `--batch_key`) |
| CPU | harmonypy 2.1 (the C++ port) |
| GPU | rapids-singlecell 0.18 `pp.harmony_integrate` |
| Output | the corrected embedding, `X_<run>`, the same size as the one it corrects |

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

## In the pipeline

Harmony is a step after the embedding, which a runs-sheet entry asks for with `integrate`:

```yaml
- route: gex:pca
  name: pca_harmony
  integrate: [none, harmony]     # pca_harmony-01 plain, pca_harmony-02 corrected
- route: atac:lsi
  integrate: harmony             # lsi_harmony
  harmony_theta: 1.0
```

- **It shares the embedding.** The corrected run and the plain one share every task up to the embedding, which is
  computed once ("compute once"); Harmony is a task of its own, `<dataset>.harmony[-NN]`, shared by the runs that
  agree on it and everything before it.
- **The batch** is the obs column `harmony_batch_key`, which defaults to `--batch_key` (default `sample`, which
  pooling fills with the samplesheet ids), so scib scores the correction against the batches it corrected. An
  entry can name another column (a chemistry, a lab). Every cell needs a value.
- **Datasets with one batch** (a sample on its own) are left out of the runs that integrate, with a warning at
  launch: there is nothing to correct. The check reads `--batch_key`; a run whose `harmony_batch_key` is another
  column with one value stops its task.
- **What the run publishes** is the corrected embedding, under the run's name, in place of the PCA or LSI it
  corrects. Its processed matrix is the embedding's (`processed/`), and its listing rows say `task` is the Harmony
  task.
- **Parameters:** `harmony_theta` (default 2), `harmony_max_iter` (default 10: harmonypy's and rapids-singlecell's
  default), `seed` (default 4: the k-means initialisation). The number of clusters is the tools' default,
  min(100, n / 30), and so are $$\sigma$$ (0.1) and the ridge penalty.
- **Engines:** `harmony_engine` (default `--engine`; `auto` puts it on the CPU). The GPU module runs
  rapids-singlecell's `harmony2` flavour. The two engines' corrections agree in
  structure, not to the last digit: compare their kNN graphs, not their coordinates.

## On the PBMC pair

PBMC10K has one sample, so this page uses the PBMC pair: PBMC10K pooled with 10x Genomics' "PBMC from a Healthy
Donor - Granulocytes Removed Through Cell Sorting (10k)", two donors on two instruments, RNA only, labelled by
CellTypist (`docs/_scripts/pbmc_pair/`). `pca` is the PCA at the pipeline's defaults; `pca_harmony` and
`pca_harmony_gpu` correct it for the sample on the CPU and on the GPU.

{% include pbmc_pair.md runs="pca,pca_harmony,pca_harmony_gpu" %}

Without a correction, the two samples sit apart inside most populations: the T cells and the monocytes each form
two groups, one per sample. Harmony mixes the samples and keeps the populations apart: iLISI rises from 0.01 to
0.47 and scib's batch-correction aggregate from 0.32 to 0.64, while bio conservation stays at 0.52. The CPU and GPU
corrections share 97% of their 15 nearest neighbours and score within 0.01 of each other, but their coordinates
differ, so their UMAPs do too: compare the two engines by their graphs.

## References

- Korsunsky et al. 2019, Fast, sensitive and accurate integration of single-cell data with Harmony, *Nature
  Methods* 16:1289, [doi:10.1038/s41592-019-0619-0](https://doi.org/10.1038/s41592-019-0619-0).
- Luecken et al. 2022, Benchmarking atlas-level data integration in single-cell genomics, *Nature Methods* 19:41,
  [doi:10.1038/s41592-021-01336-8](https://doi.org/10.1038/s41592-021-01336-8).
