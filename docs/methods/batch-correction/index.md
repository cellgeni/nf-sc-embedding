---
title: Batch correction
parent: Methods
nav_order: 4
has_children: true
redirect_from:
  - /batch-correction/
  - /batch-correction/gex/
---

# Batch correction

Cells profiled in different samples, runs or labs differ for technical reasons: chemistry, depth, ambient RNA,
handling. In a pooled dataset those differences can separate cells of the same type by batch. Batch correction
removes the variation the batch explains while keeping the variation between cell types, after the embedding
(Harmony), before it (regression), or inside it (scVI).

| Method | Where it acts | Input | Output | Routes | Status |
|---|---|---|---|---|---|
| [Harmony](harmony.md) | on the embedding: moves cells within clusters towards batch-free centroids | an embedding (PCA, BANKSY, LSI, spectral) and the batch | a corrected embedding of the same size | `gex:pca`, `gex:banksy`, `atac:lsi`, `atac:spectral`, with `integrate: harmony` | in the pipeline (0.2.0) |
| [Residual regression](residuals.md) | on the expression: regresses covariates out of each gene before PCA | log-normalised expression and covariates | residual expression, then PCA | `gex:pca`, with `regress` | in the pipeline (0.2.0) |
| [Scaling](scaling.md) | on the expression: scales each gene within each batch before PCA | log-normalised expression (or residuals) and the batch | scaled expression, then PCA | `gex:pca`, with `scale` and `scale_by` | in the pipeline (0.6.0) |
| [scVI integration](scvi.md) | in the model: the decoder is given the batch | counts and the batch | a latent space | `gex:scvi`, `gex:scanvi`, `gex:resolvi`, `gex:scviva`, `atac:peakvi`, `multiome:multivi` | in the pipeline (0.4.0) |

Harmony, the residual regression and the scaling are steps a runs-sheet entry adds to a route (`integrate`,
`regress`, `scale`:
[Runs sheet](../../reference/runs-sheet.md#steps)); the generative models correct for their batch key
(`scvi_batch_key`, default `--batch_key`), and refuse `integrate: harmony`, which would correct them twice. Embeddings corrected elsewhere can be scored
against the pipeline's baseline too ([Starting from embeddings](../../guides/from-embeddings.md)). PBMC10K is one
sample, so it cannot show a correction.

**Measuring it.** A corrected embedding should mix batches *and* keep cell types apart; one without the other is easy.
[Scoring with scib](../../guides/scib.md) scores both, with batch-correction and bio-conservation metrics, against an
uncorrected baseline. Over-correction shows as a falling bio-conservation score.

The batch is the obs column `--batch_key` (default `sample`), which pooling fills with the samplesheet ids.
