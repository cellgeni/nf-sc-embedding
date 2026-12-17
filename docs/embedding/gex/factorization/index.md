---
title: gex factorization
parent: gex embeddings
grand_parent: Embedding
nav_order: 1
has_children: true
---

# gex factorization

Factorizations of the normalised, log-transformed expression of the highly variable genes. PCA and NMF approximate
the matrix $$X$$ (cells × genes) by a product $$W H$$ of a cells × $$k$$ matrix, the embedding, and a $$k$$ × genes
matrix, the loadings or gene programmes. A spectral embedding factors a graph of cell similarities built from $$X$$
instead.

| Method | Factors | Constraint | Status |
|---|---|---|---|
| [PCA](pca.md) | orthogonal, ordered by variance | none | `gex:pca` |
| [NMF](nmf.md) | non-negative | $$W, H \ge 0$$ | planned |
| [Spectral (gex)](spectral.md) | eigenvectors of a cell-similarity graph | a graph, not the matrix itself | planned |

PCA and the planned NMF read the matrix the steps before them write: by default the
[log-normalised](../../../normalisation/gex/log1p.md) expression of the
[highly variable genes](../../../selection/gex/hvg.md). Runs that agree on those steps share their tasks.
