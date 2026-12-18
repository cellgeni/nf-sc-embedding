---
title: Methods
nav_order: 6
has_children: true
---

# Methods

A run turns counts into an embedding in steps, each done by one method: a feature selection, a normalisation and the
embedding, in the order its route and the runs sheet give ([Routes and steps](../reference/routes.md)). Batch
correction will be a step too, before, inside or after the embedding.

| Step | What it does | In the pipeline | Planned |
|---|---|---|---|
| [Feature selection](selection/index.md) | keeps the informative features | highly variable genes, accessible features | |
| [Normalisation](normalisation/index.md) | makes cells comparable and features weigh by their biology | log1p(total), TF-IDF | shifted CLR, Pearson residuals |
| [Embedding](embedding/index.md) | gives each cell a short vector | PCA, LSI, spectral | NMF, spectral on RNA, scVI |
| [Batch correction](batch-correction/index.md) | removes the variation batches explain | | Harmony, residual regression, scVI integration |

Each method page has the same sections: the method at a glance, how it works, what the pipeline does and how it
differs from the original tool, the method on PBMC10K, and references. Planned methods have the principle and the
references, and gain the rest when they join the pipeline.
