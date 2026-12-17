---
title: atac embeddings
parent: Embedding
nav_order: 2
has_children: true
---

# atac embeddings

Embeddings of chromatin accessibility counts (`atac` in the samplesheet): cells × peaks, or cells × genomic tiles,
read from `--atac_counts_key`. ATAC matrices are much sparser than RNA ones (a few per cent of a cell's peaks hold a
count, and most counts are 1 or 2) and have hundreds of thousands to millions of features, so the methods weight
features by their rarity and work on the most accessible ones.

| Kind | Methods |
|---|---|
| [atac factorization](factorization/index.md) | [LSI](factorization/lsi.md), [Spectral (atac)](factorization/spectral.md) |

Both routes read, by default, the same [TF-IDF](../../normalisation/atac/tfidf.md) of the same
[most accessible peaks](../../selection/atac/accessible.md), and share those tasks.
