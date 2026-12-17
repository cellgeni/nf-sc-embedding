---
title: atac normalisation
parent: Normalisation
nav_order: 2
has_children: true
---

# atac normalisation

Every ATAC step reads counts from `--atac_counts_key` (`X`, `layers/<name>` or `raw/X`). An ATAC count is closer to
binary than an RNA count (a peak has at most a few fragments in a cell), so its normalisation weighs each count by
the cell's depth and the peak's rarity rather than stabilising a variance.

| Method | Transformation | Status |
|---|---|---|
| [TF-IDF](tfidf.md) | $$\log(1 + s \, x / t) \cdot \log(1 + n / c)$$ | `normalize: tfidf`, default of `atac:lsi` and `atac:spectral` |
