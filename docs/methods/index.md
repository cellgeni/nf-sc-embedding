---
title: Methods
nav_order: 6
has_children: true
---

# Methods

A run turns counts into an embedding in steps, each done by one method: a feature selection, a normalisation and the
embedding, in the order its route and the runs sheet give ([Routes and steps](../reference/routes.md)), with a batch
correction before or after the embedding when the runs sheet asks for one. On a multiome dataset, a modality
integration embeds a gex run and an atac run together; on spatial data, a spatial embedding also reads the cells'
coordinates.

| Step | What it does | In the pipeline | Planned |
|---|---|---|---|
| [Feature selection](selection/index.md) | keeps the informative features | highly variable genes, accessible features | |
| [Normalisation](normalisation/index.md) | makes cells comparable and features weigh by their biology | log1p(total), TF-IDF | shifted CLR, Pearson residuals |
| [Embedding](embedding/index.md) | gives each cell a short vector | PCA, LSI, spectral, scVI, scANVI, PeakVI | NMF, spectral on RNA |
| [Batch correction](batch-correction/index.md) | removes the variation batches explain | Harmony, residual regression, scVI integration | |
| [Modality integration](multiome/index.md) | gives a multiome dataset's cells one embedding of both modalities | WNN, MOFA+, joint spectral, MultiVI | |
| [Spatial embedding](spatial/index.md) | embeds spatial data with each cell's neighbourhood or segmentation errors in mind | ResolVI, scVIVA, BANKSY | |

Each method page has the same sections: the method at a glance, how it works, what the pipeline does and how it
differs from the original tool, the method on PBMC10K (not the spatial methods: PBMC10K has no coordinates), and
references. Planned methods have the principle and the
references, and gain the rest when they join the pipeline.
