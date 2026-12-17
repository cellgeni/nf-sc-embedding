---
title: Embedding
nav_order: 6
has_children: true
---

# Embedding

An embedding gives each cell a short vector, tens of numbers instead of tens of thousands of counts, so that cells
of the same type lie close together. Everything after it (the neighbour graph, clustering, UMAP, metacells,
integration scores) works on those vectors.

Methods are sorted by modality, then by kind:

- **Factorization** writes the cells × features matrix, after a transformation, as a product of a few factors:
  cells × components times components × features. Fast, deterministic up to sign, and linear.
- **Generative models** fit a probabilistic model of the counts (a variational autoencoder for scVI), whose latent
  space is the embedding. They model batches and count noise directly, at the cost of training time and a GPU.

| Modality | Kind | Method | Route | Status |
|---|---|---|---|---|
| gex | Factorization | [PCA](gex/factorization/pca.md) | `gex:pca` | in the pipeline |
| gex | Factorization | [NMF](gex/factorization/nmf.md) | `gex:nmf` | planned |
| gex | Factorization | [Spectral (gex)](gex/factorization/spectral.md) | | planned |
| gex | Generative models | [scVI](gex/generative/scvi.md) | `gex:scvi` | planned |
| atac | Factorization | [LSI](atac/factorization/lsi.md) | `atac:lsi` | in the pipeline |
| atac | Factorization | [Spectral (atac)](atac/factorization/spectral.md) | `atac:spectral` | in the pipeline |

The steps before the embedding have pages of their own: [Normalisation](../normalisation/index.md) for RNA, and
the feature selection the ATAC routes share ([atac factorization](atac/factorization/index.md)). Batch effects are
corrected after or inside the embedding: [Batch correction](../batch-correction/index.md).

Each method page has the same sections: the method at a glance, how it works, what the pipeline does and how it
differs from the original tool, the method on PBMC10K, and references. Planned methods have the principle and the
references, and gain the rest when they join the pipeline.
