---
title: Normalisation
nav_order: 7
has_children: true
---

# Normalisation

Counts differ between cells for technical reasons (how many molecules or fragments were captured and sequenced), and
an RNA count's variance grows with its mean. Normalisation makes cells comparable and features weigh according to
their biological variation, before an embedding such as [PCA](../embedding/gex/factorization/pca.md) or
[LSI](../embedding/atac/factorization/lsi.md).

A run's normalisation is a step of its own, which the runs sheet's `normalize` names (`none` leaves it out). It
comes before or after the run's [feature selection](../selection/index.md), as `select_on` says, and normalises
every feature either way: a cell's total is over all of its features.

| Modality | Method | `normalize:` | Status |
|---|---|---|---|
| gex | [log1p(total)](gex/log1p.md): scale to a common total, log-transform | `log1pnorm` | default of `gex:pca` |
| gex | [CLR](gex/clr.md): centred log-ratio per cell | | planned |
| gex | [Pearson residuals](gex/pearson.md): residuals of a negative binomial model of the counts | | planned |
| atac | [TF-IDF](atac/tfidf.md): term frequency, log-transformed, times inverse document frequency | `tfidf` | default of `atac:lsi` and `atac:spectral` |

The normalised matrix an embedding reads is published in its dataset's `processed/` folder
([Outputs](../reference/outputs.md#processed-matrices)).
