---
title: Spectral
parent: Embedding
grand_parent: Methods
nav_order: 3
redirect_from:
  - /embedding/atac/factorization/spectral/
  - /embedding/gex/factorization/spectral/
---

# Spectral embedding
{: .no_toc }

The spectral embedding connects every pair of cells by the cosine similarity of their rows, and embeds the cells by
the leading eigenvectors of that graph, normalised by each cell's degree (Laplacian eigenmaps). It is snapATAC2's
algorithm. It never builds the cells × cells graph: the products with it go through the sparse matrix, so it scales
to hundreds of thousands of cells. The pipeline runs it on ATAC (`atac:spectral`), where by default it embeds the
[TF-IDF](../normalisation/tfidf.md) of the [most accessible peaks](../selection/accessible.md), the matrix LSI
factors. On RNA it is planned ([below](#on-rna)).

1. TOC
{:toc}

## At a glance

| Route | `atac:spectral` = `accessible` → `tfidf` → `spectral` (default steps) |
|---|---|
| Input | the matrix the run's steps write: the TF-IDF, or the counts with `normalize: none`; no negative values |
| CPU | snapATAC2 `tl.spectral` (cosine, matrix-free), with every feature weighing 1 |
| GPU | a CuPy port of the same algorithm, with cupyx's `eigsh` |
| Output | `obsm['X_spectral']`, cells × up to `spectral_n_comps`; eigenvalues in `uns['spectral_eigenvalue']` |
| Deterministic | yes, given the seed (the eigensolver's start vector) |

## How it works

Let $$m_{if}$$ be the value of cell $$i$$ in the selected feature $$f$$, for $$n$$ cells: by default its TF-IDF.

1. **Unit length:** each cell's vector is scaled to length 1, $$\hat m_i = m_i / \lVert m_i \rVert$$, so the
   similarity of two cells is their cosine, $$A_{ij} = \hat m_i^\top \hat m_j$$ ($$i \ne j$$), and depth drops out.
2. **Degrees:** $$d_i = \sum_{j \ne i} A_{ij} = \sum_f \hat m_{if} \left(\textstyle\sum_j \hat m_{jf} - \hat m_{if}\right)$$,
   computed from the column sums without forming $$A$$.
3. **Normalised graph:** $$D^{-1/2} A D^{-1/2} = \tilde M \tilde M^\top - D^{-1}$$, with
   $$\tilde M = D^{-1/2} \hat M$$. Its products with a vector need two sparse products and a diagonal: that is the
   matrix-free part.
4. **Eigenvectors:** the `spectral_n_comps` eigenvalues of largest magnitude, by Lanczos iterations (ARPACK on CPU,
   cupyx on GPU), sorted from the largest. The largest is 1, with an eigenvector proportional to
   $$\sqrt{d_i}$$.
5. **Weighting** (`spectral_weighted_by_sd`, the default): only positive eigenvalues are kept, and each eigenvector
   is scaled by $$\sqrt{\lambda}$$, so components that carry more of the graph's structure weigh more. The embedding
   may then have fewer columns than `spectral_n_comps`.

The eigenvectors with the largest eigenvalues vary slowly over the graph: strongly similar cells get close
coordinates. Unlike LSI, which projects the cells linearly, the embedding follows the graph's clusters and paths.

**Feature weights belong to the normalisation.** snapATAC2 weights each feature by its rarity inside the similarity,
$$m_{if} \log(n / \mathrm{df}_f)$$, where $$\mathrm{df}_f$$ is the number of cells with a count in $$f$$. Here every
feature weighs 1, and the weighting is the step before: the TF-IDF by default, so the spectral embedding and LSI
read the same matrix and share its task. Given a matrix already weighted by snapATAC2's IDF, the step gives exactly
snapATAC2's embedding. A matrix with negative values is refused: their cosines could be negative, which the graph
cannot take.

**Why not another library's spectral embedding.** scikit-learn's `SpectralEmbedding` builds its affinity matrix
in memory: its RBF kernel of 115,503 cells is a dense 53 GB matrix. cuML 26.6's builds only a nearest-neighbours graph,
which needs an exact cosine kNN search first and is not the full graph. snapATAC2 and the port compute the full
cosine graph without forming it.

## In the pipeline

| Parameter | Default | |
|---|---|---|
| `spectral_n_comps` | 50 | eigenvectors computed |
| `spectral_weighted_by_sd` | true | keep positive eigenvalues, scale by their square roots |
| `seed` | 4 | the eigensolver's start vector |
| `spectral_engine` | `auto` (GPU) | `cpu` or `gpu` |
| `atac_counts_key` | `X` | where the counts are, read when no step before normalises |

The selection's and the TF-IDF's parameters (`accessible_*`, `tfidf_scale_factor`) are part of the run: see
[Accessible features](../selection/accessible.md) and [TF-IDF](../normalisation/tfidf.md).

**Cells similar to no other cell** (most have no values in the selected features) have degree 0. Both engines embed
them at the origin and the step's summary counts them (`n_isolated`). snapATAC2 on its own would give each one an
eigenvalue-1 component of its own, mixed with the trivial one: on REQ-85978's pooled object, 6 such cells made 6 of
the 27 components kept, held 92% of the embedding's variance, and none of its biology. It also fails (ARPACK error
-9999) on a cell whose features no other cell has. So the CPU path runs snapATAC2 on the other cells, with feature
weights of one: exactly its embedding of them, without those components.

**The GPU port** computes the same matrix and eigenvectors. Measured with snapATAC2's IDF weighting, on 115,503 cells
and 500,000 peaks, its eigenvalues agreed with snapATAC2's to 1e-8, every component's correlation was 1.0, and the
scib scores were the same; it took 51 s on an L40S against 11 min on one CPU. It computes a cell's degree as
$$\sum_f \hat m_{if}(\sum_j \hat m_{jf} - \hat m_{if})$$, which is exactly 0 for an isolated cell (snapATAC2's
$$\hat m_i^\top (\hat M^\top \mathbf{1}) - 1$$ leaves float32 rounding noise).

## On PBMC10K

The `spectral` run on the same 100,000 peaks as LSI. Of the 50 eigenvectors computed, 44 had positive eigenvalues
and were kept.

{% include pbmc10k.md modality="atac" runs="spectral" %}

The groups are those of LSI, with the monocytes and dendritic cells to one side, B cells and NK cells at the ends,
and the T-cell subsets in one group, the cytotoxic ones to one side of it.

The first eigenvector, the trivial one proportional to $$\sqrt{d_i}$$, correlates with the cells' log total counts
at 0.88 (no other above 0.25): a cell with more counts is similar to more cells. snapATAC2 keeps it, as the
pipeline does; it is one of 44 components here.

## On RNA

{: .planned }
Not in the pipeline yet. This section describes the method; it gains a route, its parameters and its PBMC10K figure
when it is implemented.

On RNA, a spectral embedding keeps the neighbourhood structure of the cells rather than the directions of largest
variance, and follows curved trajectories that a linear projection such as [PCA](pca.md) flattens.

| Route | none yet |
|---|---|
| Input | log-normalised expression of the highly variable genes, or a PCA of it |
| Tools | snapATAC2's `tl.spectral` takes any feature matrix; scanpy's `tl.diffmap` is the diffusion-map variant on the kNN graph |
| Output | cells × $$k$$ eigenvectors |

- **The graph:** the cosine similarities of the cells' expression vectors, as for ATAC, or a kNN graph with Gaussian
  weights. Its normalisation and eigenvectors are those [above](#how-it-works).
- **Diffusion maps** use the eigenvectors of the random-walk matrix $$D^{-1} A$$, scaled by $$\lambda^t$$ (the
  weighting above is $$t = 1/2$$). That matrix has the same eigenvalues as the normalised graph, and its eigenvectors
  are those above divided by $$\sqrt{d_i}$$: the first is constant, so diffusion maps drop it.
- **PCA first:** on RNA the graph is usually built on the principal components, and the spectral embedding then adds
  the graph's non-linear view, as scanpy's diffusion maps do for trajectories.

## References

- Zhang et al. 2024, SnapATAC2: a fast, scalable and versatile tool for analysis of single-cell omics data,
  *Nature Methods* 21:217, [doi:10.1038/s41592-023-02139-9](https://doi.org/10.1038/s41592-023-02139-9).
- Belkin & Niyogi 2003, Laplacian eigenmaps for dimensionality reduction and data representation, *Neural
  Computation* 15:1373, [doi:10.1162/089976603321780317](https://doi.org/10.1162/089976603321780317).
- Ng, Jordan & Weiss 2001, On spectral clustering: analysis and an algorithm, *Advances in Neural Information
  Processing Systems* 14.
- Haghverdi, Buettner & Theis 2015, Diffusion maps for high-dimensional single-cell analysis of differentiation
  data, *Bioinformatics* 31:2989, [doi:10.1093/bioinformatics/btv325](https://doi.org/10.1093/bioinformatics/btv325).
- Source: [`snapatac2_spectral.py`](https://github.com/cellgeni/nf-sc-embedding/blob/main/modules/cellgeni/snapatac2/spectral/resources/usr/bin/snapatac2_spectral.py)
  (CPU), [`cupy_spectral.py`](https://github.com/cellgeni/nf-sc-embedding/blob/main/modules/cellgeni/cupy/spectral/resources/usr/bin/cupy_spectral.py)
  (the GPU port).
