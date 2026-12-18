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
| [Harmony](harmony.md) | on the PCA: moves cells within clusters towards batch-free centroids | an embedding (PCA) and the batch | a corrected embedding of the same size | none yet | planned (`gex:pca+harmony`) |
| [Residual regression](residuals.md) | on the expression: regresses covariates out of each gene before PCA | log-normalised expression and covariates | residual expression, then PCA | none yet | planned (`gex:pca_regress`) |
| [scVI integration](scvi.md) | in the model: the decoder is given the batch | counts and the batch | a latent space | none yet | planned (`gex:scvi`) |

None is in the pipeline yet: the pages describe the methods planned, and gain their parameters, figures and scores
when they are implemented. Until then, embeddings corrected elsewhere can be scored against the pipeline's baseline
([Starting from embeddings](../../guides/from-embeddings.md)). PBMC10K is one sample, so the method pages will show a
dataset with batches instead.

**Measuring it.** A corrected embedding should mix batches *and* keep cell types apart; one without the other is easy.
[Scoring with scib](../../guides/scib.md) scores both, with batch-correction and bio-conservation metrics, against an
uncorrected baseline. Over-correction shows as a falling bio-conservation score.

The batch is the obs column `--batch_key` (default `sample`), which pooling fills with the samplesheet ids.
