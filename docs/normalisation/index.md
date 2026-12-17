---
title: Normalisation
nav_order: 7
has_children: true
---

# Normalisation

RNA counts differ between cells for technical reasons (how many molecules were captured and sequenced) and their
variance grows with their mean. Normalisation and variance stabilisation make cells comparable and genes weigh
according to their biological variation, before an embedding such as [PCA](../embedding/gex/factorization/pca.md).

| Modality | Method | Status |
|---|---|---|
| gex | [log1p(total)](gex/log1p.md): scale to a common total, log-transform, select highly variable genes | in `gex:pca` |
| gex | [CLR](gex/clr.md): centred log-ratio per cell | planned |
| gex | [Pearson residuals](gex/pearson.md): residuals of a negative binomial model of the counts | planned |

ATAC routes normalise inside their own step: LSI's TF-IDF and the spectral embedding's IDF weights and cosine
similarity ([atac factorization](../embedding/atac/factorization/index.md)).
