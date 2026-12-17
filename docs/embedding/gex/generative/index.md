---
title: gex generative models
parent: gex embeddings
grand_parent: Embedding
nav_order: 2
has_children: true
---

# gex generative models

A generative model describes how the counts could have been produced: each cell has a position in a small latent
space, and a decoder turns that position, the cell's sequencing depth and its batch into the expected count of every
gene, under a count distribution (negative binomial, or zero-inflated). Fitting the model to the counts gives each
cell its latent position, which is the embedding.

They work on raw counts, so they need no log transformation, and they correct batches by giving the decoder the
batch: the latent space then holds what the batch does not explain. The price is training (minutes to hours on a
GPU) and results that depend on the seed and the hardware.

| Method | Model | Status |
|---|---|---|
| [scVI](scvi.md) | variational autoencoder, negative binomial counts | planned (`gex:scvi`) |
