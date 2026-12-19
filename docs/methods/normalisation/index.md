---
title: Normalisation
parent: Methods
nav_order: 2
has_children: true
redirect_from:
  - /normalisation/
  - /normalisation/atac/
  - /normalisation/gex/
---

# Normalisation

Counts differ between cells for technical reasons (how many molecules or fragments were captured and sequenced), and
an RNA count's variance grows with its mean. Normalisation makes cells comparable and features weigh according to
their biological variation, before an embedding such as [PCA](../embedding/pca.md) or
[LSI](../embedding/lsi.md).

A run's normalisation is a step of its own, which the runs sheet's `normalize` names (`none` leaves it out). It
comes before or after the run's [feature selection](../selection/index.md), as `select_on` says, and normalises
every feature either way: a cell's total is over all of its features.

| Method | Transformation | `normalize:` | Routes | Status |
|---|---|---|---|---|
| [log1p(total)](log1p.md): scale to a common total, log-transform | $$\log(1 + s \, x / t)$$ | `log1pnorm` | `gex:pca`, `gex:banksy`; `gex:scvi`, `gex:scanvi` for their gene selection only (default) | in the pipeline |
| [TF-IDF](tfidf.md): term frequency, log-transformed, times inverse document frequency | $$\log(1 + s \, x / t) \cdot \log(1 + n / c)$$ | `tfidf` | `atac:lsi` (default), `atac:spectral` (default) | in the pipeline |
| [Shifted CLR](shifted-clr.md): log with a pseudocount set by the overdispersion, centred per cell | $$\log(1 + 4 \alpha x)$$, minus its mean over the cell's genes | `pflog` | `gex:pca`, `gex:banksy` | in the pipeline |
| [Pearson residuals](pearson.md): residuals of a negative binomial model of the counts | $$(x - \mu)/\sqrt{\mu + \mu^2/\theta}$$ | `pearson_residuals` | `gex:pca`, `gex:banksy` | in the pipeline |

Shifted CLR and Pearson residuals write a dense matrix, which a large dataset may not fit in memory: their pages
give the size. So they come after a selection on the counts (`select_on` defaults to `counts` for them, and
`normalized` is refused), and write only the selected genes; their totals, centring and overdispersion are still over
every gene.

## The counts

Every step reads counts from its modality's key, `--gex_counts_key` or `--atac_counts_key` (`X`, `layers/<name>` or
`raw/X`), unless a step before it wrote a normalised matrix.

- **RNA:** the normalisation and selection steps refuse values that are not whole numbers: log-normalised data given
  as counts would be normalised twice. An RNA count's variance grows with its mean, so its normalisation stabilises
  the variance as well as removing depth.
- **ATAC:** a count is closer to binary than an RNA count (a peak has at most a few fragments in a cell), so its
  normalisation weighs each count by the cell's depth and the peak's rarity rather than stabilising a variance.

## Outputs

The normalised matrix an embedding reads is published in its dataset's `processed/` folder
([Outputs](../../reference/outputs.md#processed-matrices)).
