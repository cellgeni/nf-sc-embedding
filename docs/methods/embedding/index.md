---
title: Embedding
parent: Methods
nav_order: 3
has_children: true
redirect_from:
  - /embedding/
  - /embedding/atac/
  - /embedding/atac/factorization/
  - /embedding/gex/
  - /embedding/gex/factorization/
  - /embedding/gex/generative/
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
| gex | Factorization | [PCA](pca.md) | `gex:pca` | in the pipeline |
| gex | Factorization | [NMF](nmf.md) | `gex:nmf` | planned |
| gex | Factorization | [Spectral (gex)](spectral.md) | | planned |
| gex | Generative models | [scVI](scvi.md) | `gex:scvi` | planned |
| atac | Factorization | [LSI](lsi.md) | `atac:lsi` | in the pipeline |
| atac | Factorization | [Spectral (atac)](spectral.md) | `atac:spectral` | in the pipeline |

The steps before the embedding have pages of their own: [Normalisation](../normalisation/index.md) and
[Feature selection](../selection/index.md). Batch effects are
corrected after or inside the embedding: [Batch correction](../batch-correction/index.md).

Each method page has the same sections: the method at a glance, how it works, what the pipeline does and how it
differs from the original tool, the method on PBMC10K, and references. Planned methods have the principle and the
references, and gain the rest when they join the pipeline.
