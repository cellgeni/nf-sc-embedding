---
title: gex embeddings
parent: Embedding
nav_order: 1
has_children: true
---

# gex embeddings

Embeddings of RNA counts (`gex` in the samplesheet). Every RNA route starts from whole-number counts, read from
`--gex_counts_key`, and by default normalises them ([log1p(total)](../../normalisation/gex/log1p.md)) and keeps the
[highly variable genes](../../selection/gex/hvg.md) first.

| Kind | Methods |
|---|---|
| [gex factorization](factorization/index.md) | [PCA](factorization/pca.md), [NMF](factorization/nmf.md) (planned), [Spectral (gex)](factorization/spectral.md) (planned) |
| [gex generative models](generative/index.md) | [scVI](generative/scvi.md) (planned) |
