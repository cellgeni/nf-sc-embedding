---
title: Joint spectral
parent: Modality integration
grand_parent: Methods
nav_order: 3
---

# Joint spectral embedding
{: .no_toc }

The joint spectral embedding is the [spectral embedding](../embedding/spectral.md) of two modalities at once. Each
modality connects every pair of cells by the cosine similarity of their rows; the two graphs are added, and the
cells are embedded by the leading eigenvectors of the sum, normalised by each cell's degree. Two cells are close when
they are similar in both modalities, or very similar in one. It is snapATAC2's `multi_spectral`, and like the
single-modality embedding it never builds the cells × cells graphs.

1. TOC
{:toc}

## At a glance

| Route | `multiome:spectral`, with `gex_run` and `atac_run` |
|---|---|
| Input | the counts of both modalities, in the features of the two runs: by default the highly variable genes and the most accessible peaks |
| CPU | snapATAC2 2.10 `tl.multi_spectral` |
| GPU | none |
| Output | `X_<run>`, cells × up to `multispectral_n_comps`; eigenvalues in `uns['multispectral_eigenvalue']` |
| Deterministic | yes, given the seed (the eigensolver's start vector) |

## How it works

Let $$m^{(g)}_i$$ and $$m^{(a)}_i$$ be cell $$i$$'s counts in the selected genes and peaks.

1. **Each modality's graph.** Each feature is weighted by its rarity, $$m_{if} \log(n / \mathrm{df}_f)$$, where
   $$\mathrm{df}_f$$ is the number of cells with a count in $$f$$, and each cell's vector is scaled to length 1. The
   cosine of two cells' vectors is their similarity in that modality, $$A^{(g)}_{ij}$$ and $$A^{(a)}_{ij}$$.
2. **The joint graph:** $$A = A^{(g)} + A^{(a)}$$ (snapATAC2's weights, equal by default), without the diagonal. Its
   degrees $$d_i$$ and its products with a vector come from the two sparse matrices, as for one modality.
3. **Eigenvectors** of the normalised graph $$D^{-1/2} A D^{-1/2}$$: the `multispectral_n_comps` largest, by Lanczos
   iterations, sorted from the largest. The first is the trivial one, proportional to $$\sqrt{d_i}$$.
4. **Weighting** (`multispectral_weighted_by_sd`, the default): only positive eigenvalues are kept and each
   eigenvector is scaled by $$\sqrt{\lambda}$$, so the embedding may have fewer columns than asked for.

Both cosines lie between 0 and 1, so neither modality dominates by its scale, and a pair of cells similar in both
modalities is linked more strongly than a pair similar in one. Unlike [WNN](wnn.md), the balance between the
modalities is the same for every cell.

## In the pipeline

```yaml
- route: gex:pca
- route: atac:lsi
- route: multiome:spectral   # multispectral
  gex_run: pca
  atac_run: lsi
```

- **It reads counts.** snapATAC2 weights each modality's features by IDF itself, so it reads the counts
  (`gex_counts_key`, `atac_counts_key`) in the features each run's embedding read: the genes of the gex run's
  processed matrix, the peaks of the atac run's, or the selection's mask. A normalised matrix would be weighted
  twice. Counts must not be negative.
- **The run is named `multispectral`** by default: `spectral` names the ATAC route's runs, and run names are unique
  across modalities.
- **Cells similar to no other cell** in either modality (most have no counts in the selected features) are embedded
  at the origin and counted in the step's summary (`n_isolated`), as in the
  [single-modality step](../embedding/spectral.md#in-the-pipeline): snapATAC2 would give each one a component of its
  own.
- **Parameters:**

| Parameter | Default | |
|---|---|---|
| `gex_run`, `atac_run` | (required) | the runs whose features it reads |
| `multispectral_n_comps` | 30 | eigenvectors computed |
| `multispectral_weighted_by_sd` | true | keep positive eigenvalues, scale by their square roots |
| `seed` | 4 | the eigensolver's start vector |
| `gex_counts_key`, `atac_counts_key` | `X` | where the counts are |

The GPU port of the single-modality step ([Spectral](../embedding/spectral.md)) does not cover two modalities yet.

## On PBMC10K

The `multispectral` run, on the counts of the `pca` run's 5,000 genes and the `lsi` run's 100,000 peaks.

{% include pbmc10k.md modality="multiome" runs="multispectral" %}

## References

- Zhang et al. 2024, SnapATAC2: a fast, scalable and versatile tool for analysis of single-cell omics data,
  *Nature Methods* 21:217, [doi:10.1038/s41592-023-02139-9](https://doi.org/10.1038/s41592-023-02139-9).
- Source: [`snapatac2_multispectral.py`](https://github.com/cellgeni/nf-sc-embedding/blob/main/modules/cellgeni/snapatac2/multispectral/resources/usr/bin/snapatac2_multispectral.py).
