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

| Modality | Method | Where it acts | Status |
|---|---|---|---|
| gex | [Harmony](harmony.md) | on the PCA: moves cells within clusters towards batch-free centroids | planned (`+harmony`) |
| gex | [Residual regression](residuals.md) | on the expression: regresses covariates out of each gene before PCA | planned (`gex:pca_regress`) |
| gex | [scVI integration](scvi.md) | in the model: the decoder is given the batch | planned (`gex:scvi`) |

**Measuring it.** A corrected embedding should mix batches *and* keep cell types apart; one without the other is easy.
[Scoring with scib](../../guides/scib.md) scores both, with batch-correction and bio-conservation metrics, against an
uncorrected baseline. Over-correction shows as a falling bio-conservation score.

The batch is the obs column `--batch_key` (default `sample`), which pooling fills with the samplesheet ids.
