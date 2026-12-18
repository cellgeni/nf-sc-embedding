---
title: scVI integration
parent: Batch correction
grand_parent: Methods
nav_order: 3
redirect_from:
  - /batch-correction/gex/scvi/
---

# scVI integration
{: .no_toc }

{: .planned }
Not in the pipeline yet: route `gex:scvi`. The model is described on [scVI](../embedding/scvi.md);
this page is about its use for integration.

scVI corrects batches inside the model rather than after it: its decoder is given each cell's batch, so the latent
space does not need to encode the batch, and cells of the same type from different batches share latent positions.
In the scib benchmark of Luecken et al. 2022, scVI and its label-aware variant scANVI were among the best methods for
complex integration tasks, such as atlases of many labs and protocols.

1. TOC
{:toc}

## At a glance

| Route | `gex:scvi` (planned) |
|---|---|
| Input | counts of highly variable genes (often `seurat_v3` within batches), and `--batch_key` |
| Tool | scvi-tools `SCVI` (scANVI with labels), on GPU |
| Output | `obsm['X_scvi']`, the latent means |
| Deterministic | no: depends on the seed and the hardware |

## How it works

The decoder models the expected expression of gene $$g$$ in cell $$n$$ as
$$\ell_n \, \operatorname{softmax}(f(z_n, s_n))_g$$, where $$s_n$$ is the batch. Training maximises the evidence
lower bound, so the encoder learns a $$z_n$$ from which, *together with* $$s_n$$, the counts are well explained. The
batch's effect is carried by $$s_n$$, and $$z_n$$ keeps the rest.

- **Non-linear and per cell type:** the network can give each batch a different effect in each region of the latent
  space, which a regression cannot.
- **Gene selection within batches** (`hvg_batch_key`) avoids keeping genes that vary only between batches.
- **Over-correction** happens when a cell type exists in one batch only, or when the batch is confounded with
  biology (each disease state in its own batch); scib's bio-conservation metrics show it.
- **Counterfactuals:** the decoder can predict a cell's expression as if it came from another batch, giving
  batch-corrected expression as well as an embedding.

## References

- Lopez, Regier, Cole, Jordan & Yosef 2018, Deep generative modeling for single-cell transcriptomics, *Nature
  Methods* 15:1053, [doi:10.1038/s41592-018-0229-2](https://doi.org/10.1038/s41592-018-0229-2).
- Xu et al. 2021, Probabilistic harmonization and annotation of single-cell transcriptomics data with deep generative
  models, *Molecular Systems Biology* 17:e9620, [doi:10.15252/msb.20209620](https://doi.org/10.15252/msb.20209620).
- Luecken et al. 2022, Benchmarking atlas-level data integration in single-cell genomics, *Nature Methods* 19:41,
  [doi:10.1038/s41592-021-01336-8](https://doi.org/10.1038/s41592-021-01336-8).
