---
title: Spectral (atac)
parent: atac factorization
grand_parent: atac embeddings
nav_order: 2
---

# Spectral embedding of ATAC
{: .no_toc }

snapATAC2's spectral embedding connects every pair of cells by the cosine similarity of their IDF-weighted counts,
and embeds the cells by the leading eigenvectors of that graph, normalised by each cell's degree (Laplacian
eigenmaps). It never builds the cells × cells graph: the products with it go through the sparse counts, so it
scales to hundreds of thousands of cells.

1. TOC
{:toc}

## At a glance

| Route | `atac:spectral` = `selectfeatures` → `spectral` |
|---|---|
| Input | ATAC counts, cells × peaks (or tiles), and the [selected features](index.md#feature-selection) |
| CPU | snapATAC2 `tl.spectral` (cosine, matrix-free; Nyström and Jaccard optional) |
| GPU | a CuPy port of snapATAC2's cosine algorithm, with cupyx's `eigsh` |
| Output | `obsm['X_spectral']`, cells × up to `spectral_n_comps`; eigenvalues in `uns['spectral_eigenvalue']` |
| Deterministic | yes, given the seed (the eigensolver's start vector) |

## How it works

Let $$x_{if}$$ be the counts of cell $$i$$ in the selected feature $$f$$, for $$n$$ cells.

1. **Feature weights:** each count is weighted by the rarity of its feature,
   $$\tilde x_{if} = x_{if} \log\frac{n}{\mathrm{df}_f},$$
   where $$\mathrm{df}_f$$ is the number of cells with a count in $$f$$.
2. **Unit length:** each cell's vector is scaled to length 1, $$\hat x_i = \tilde x_i / \lVert \tilde x_i \rVert$$,
   so the similarity of two cells is their cosine, $$A_{ij} = \hat x_i^\top \hat x_j$$ ($$i \ne j$$), and depth
   drops out.
3. **Degrees:** $$d_i = \sum_{j \ne i} A_{ij} = \sum_f \hat x_{if} \left(\textstyle\sum_j \hat x_{jf} - \hat x_{if}\right)$$,
   computed from the column sums without forming $$A$$.
4. **Normalised graph:** $$D^{-1/2} A D^{-1/2} = \tilde X \tilde X^\top - D^{-1}$$, with
   $$\tilde X = D^{-1/2} \hat X$$. Its products with a vector need two sparse products and a diagonal: that is the
   matrix-free part.
5. **Eigenvectors:** the `spectral_n_comps` eigenvalues of largest magnitude, by Lanczos iterations (ARPACK on CPU,
   cupyx on GPU), sorted from the largest. The largest is 1, with an eigenvector proportional to
   $$\sqrt{d_i}$$.
6. **Weighting** (`spectral_weighted_by_sd`, the default): only positive eigenvalues are kept, and each eigenvector
   is scaled by $$\sqrt{\lambda}$$, so components that carry more of the graph's structure weigh more. The embedding
   may then have fewer columns than `spectral_n_comps`.

The eigenvectors with the largest eigenvalues vary slowly over the graph: strongly similar cells get close
coordinates. Unlike LSI, which projects the cells linearly, the embedding follows the graph's clusters and paths.

## In the pipeline

| Parameter | Default | |
|---|---|---|
| `spectral_n_comps` | 50 | eigenvectors computed |
| `spectral_weighted_by_sd` | true | keep positive eigenvalues, scale by their square roots |
| `spectral_distance_metric` | `cosine` | or `jaccard` (CPU only) |
| `spectral_sample_size` | none | Nyström landmark cells: a count, or a fraction ≤ 1 (CPU only) |
| `seed` | 4 | the eigensolver's start vector |
| `spectral_engine` | `auto` (GPU) | `cpu` or `gpu` |

**Cells similar to no other cell** (most have no counts in the selected features) have degree 0. Both engines embed
them at the origin and the step's summary counts them (`n_isolated`). snapATAC2 on its own would give each one an
eigenvalue-1 component of its own, mixed with the trivial one: on REQ-85978's pooled object, 6 such cells made 6 of
the 27 components kept, held 92% of the embedding's variance, and none of its biology. It also fails (ARPACK error
-9999) on a cell whose features no other cell has. So the CPU path runs snapATAC2 on the other cells, with the feature
weights it computes from every cell: exactly its embedding of them, without those components.

**The GPU port** computes the same matrix and eigenvectors: on 115,503 cells and 500,000 peaks its eigenvalues agree
with snapATAC2's to 1e-8, every component's correlation is 1.0, and the scib scores are the same; it took 51 s on an
L40S against 11 min on one CPU. It computes a cell's degree as $$\sum_f \hat x_{if}(\sum_j \hat x_{jf} - \hat x_{if})$$,
which is exactly 0 for an isolated cell (snapATAC2's $$\hat x_i^\top (\hat X^\top \mathbf{1}) - 1$$ leaves float32
rounding noise). It has no Nyström sampling and no Jaccard similarity.

snapATAC2's Jaccard and Nyström paths weight features by $$\log(n / (1 + \mathrm{df}_f))$$, not
$$\log(n / \mathrm{df}_f)$$: the GPU port first used that formula, and its eigenvalues were off by about 1e-4.

## On PBMC10K

The `spectral` run on the same 100,000 peaks as LSI. Of the 50 eigenvectors computed, 44 had positive eigenvalues
and were kept.

{% include pbmc10k.md modality="atac" runs="spectral" %}

The groups are those of LSI, with the monocytes and dendritic cells to one side, B cells and NK cells at the ends,
and the T-cell subsets in one group, the cytotoxic ones to one side of it.

The first eigenvector, the trivial one proportional to $$\sqrt{d_i}$$, correlates with the cells' log total counts
at 0.87 (no other above 0.17): a cell with more counts is similar to more cells. snapATAC2 keeps it, as the
pipeline does; it is one of 44 components here.

## References

- Zhang et al. 2024, SnapATAC2: a fast, scalable and versatile tool for analysis of single-cell omics data,
  *Nature Methods* 21:217, [doi:10.1038/s41592-023-02139-9](https://doi.org/10.1038/s41592-023-02139-9).
- Belkin & Niyogi 2003, Laplacian eigenmaps for dimensionality reduction and data representation, *Neural
  Computation* 15:1373, [doi:10.1162/089976603321780317](https://doi.org/10.1162/089976603321780317).
- Ng, Jordan & Weiss 2001, On spectral clustering: analysis and an algorithm, *Advances in Neural Information
  Processing Systems* 14.
- Source: [`snapatac2_spectral.py`](https://github.com/cellgeni/nf-sc-embedding/blob/main/modules/cellgeni/snapatac2/spectral/resources/usr/bin/snapatac2_spectral.py).
