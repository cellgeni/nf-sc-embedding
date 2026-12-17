---
title: gex batch correction
parent: Batch correction
nav_order: 1
has_children: true
---

# gex batch correction

Batch correction of RNA embeddings. None is in the pipeline yet: the pages describe the methods planned, and gain
their parameters, figures and scores when they are implemented. Until then, embeddings corrected elsewhere can be
scored with the pipeline's baseline ([Starting from embeddings](../../guides/from-embeddings.md)).

| Method | Input | Output | Status |
|---|---|---|---|
| [Harmony](harmony.md) | an embedding (PCA) and the batch | a corrected embedding of the same size | planned: `gex:pca+harmony` |
| [Residual regression](residuals.md) | log-normalised expression and covariates | residual expression, then PCA | planned: `gex:pca_regress` |
| [scVI integration](scvi.md) | counts and the batch | a latent space | planned: `gex:scvi` |

PBMC10K is one sample, so the method pages will show a dataset with batches instead.
