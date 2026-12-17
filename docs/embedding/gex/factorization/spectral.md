---
title: Spectral (gex)
parent: gex factorization
grand_parent: gex embeddings
nav_order: 3
---

# Spectral embedding of RNA
{: .no_toc }

{: .planned }
Not in the pipeline yet. This page describes the method; it gains a route, its parameters and its PBMC10K figure
when it is implemented.

A spectral embedding places cells by the eigenvectors of a graph of their similarities, so that cells connected by
strong edges get close coordinates. It is the method behind the [ATAC spectral route](../../atac/factorization/spectral.md),
applied to RNA: it keeps the neighbourhood structure of the cells rather than the directions of largest variance,
and follows curved trajectories that a linear projection flattens.

1. TOC
{:toc}

## At a glance

| Route | none yet |
|---|---|
| Input | log-normalised expression of the highly variable genes, or a PCA of it |
| Tools | snapATAC2's `tl.spectral` takes any feature matrix; scanpy's `tl.diffmap` is the diffusion-map variant on the kNN graph |
| Output | cells × $$k$$ eigenvectors |

## How it works

1. **Similarities:** a weighted graph $$A$$ of the cells: cosine similarities of their expression vectors, or a kNN
   graph with Gaussian weights.
2. **Normalisation:** with $$D$$ the diagonal matrix of degrees $$d_i = \sum_j A_{ij}$$, the normalised similarity
   $$D^{-1/2} A D^{-1/2}$$, whose eigenvalues lie in $$[-1, 1]$$.
3. **Eigenvectors:** the $$k$$ eigenvectors of largest eigenvalue, after the trivial one, are the embedding
   (Laplacian eigenmaps: the smallest eigenvectors of the normalised Laplacian $$I - D^{-1/2} A D^{-1/2}$$).

The eigenvectors minimise $$\sum_{ij} A_{ij} \lVert y_i - y_j \rVert^2$$ under a normalisation: strongly similar cells
get close coordinates, whatever the shape of the manifold they lie on. Diffusion maps use the same eigenvectors of
the random-walk matrix $$D^{-1} A$$, scaled by powers of their eigenvalues.

On RNA, PCA usually comes first and the graph is built on the principal components: the spectral embedding then
adds the graph's non-linear view, as scanpy's diffusion maps do for trajectories.

## References

- Belkin & Niyogi 2003, Laplacian eigenmaps for dimensionality reduction and data representation, *Neural
  Computation* 15:1373, [doi:10.1162/089976603321780317](https://doi.org/10.1162/089976603321780317).
- Haghverdi, Buettner & Theis 2015, Diffusion maps for high-dimensional single-cell analysis of differentiation
  data, *Bioinformatics* 31:2989, [doi:10.1093/bioinformatics/btv325](https://doi.org/10.1093/bioinformatics/btv325).
- Zhang et al. 2024, SnapATAC2: a fast, scalable and versatile tool for analysis of single-cell omics data,
  *Nature Methods* 21:217, [doi:10.1038/s41592-023-02139-9](https://doi.org/10.1038/s41592-023-02139-9).
