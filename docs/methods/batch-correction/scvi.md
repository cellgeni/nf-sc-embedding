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

The model is described on [scVI](../embedding/scvi.md); this page is about its use for integration, which
[scANVI](../embedding/scanvi.md), [PeakVI](../embedding/peakvi.md) and [MultiVI](../multiome/multivi.md) share.

scVI corrects batches inside the model rather than after it: its decoder is given each cell's batch, so the latent
space does not need to encode the batch, and cells of the same type from different batches share latent positions.
In the scib benchmark of Luecken et al. 2022, scVI and its label-aware variant scANVI were among the best methods for
complex integration tasks, such as atlases of many labs and protocols.

1. TOC
{:toc}

## At a glance

| Route | `gex:scvi`, `gex:scanvi` (and `atac:peakvi`, `multiome:multivi`) |
|---|---|
| Input | counts of the run's genes, and the batch column `scvi_batch_key` (default `--batch_key`) |
| Tool | scvi-tools `SCVI` (`SCANVI` with labels), on the GPU by default |
| Output | `X_<run>`, the latent means |
| Deterministic | on the same hardware and software, given the seed |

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

## In the pipeline

```yaml
- route: gex:pca                    # pca: uncorrected
- route: gex:scvi                   # scvi: corrected for --batch_key inside the model
- route: gex:scvi
  name: scvi_v3                     # scvi-tools' tutorials' selection: seurat_v3 on the counts, within batches
  normalize: none
  hvg_flavor: seurat_v3
  hvg_batch_key: sample
- route: gex:scanvi                 # scanvi: scvi's model, continued with --label_key
```

- **The batch** is `scvi_batch_key` for scVI and scANVI, `peakvi_batch_key` and `multivi_batch_key` for the
  others, each defaulting to `--batch_key`. `none` models no batch. A dataset without the column counts as one
  batch, as everywhere in the pipeline: a single sample has no `sample` column, which pooling adds.
- **Further covariates** (scVI only): `scvi_categorical_covariate_keys` (a donor, a protocol) and
  `scvi_continuous_covariate_keys` (`pct_counts_mt`), obs columns joined by commas. The decoder is given them as it
  is the batch, so the latent space need not encode them either.
- **No `integrate` step:** the correction is the model's, so a generative model's run with `integrate: harmony` is
  allowed but corrects an already corrected embedding. A dataset with one batch still gets the run: the model then
  corrects nothing, and the embedding is scVI's.
- **scib** scores the runs against the folder's PCA baseline, as every gex run
  ([Scoring with scib](../../guides/scib.md)).

## On the PBMC pair

PBMC10K and the sorted PBMC 10k, pooled, with scVI and scANVI corrected for the sample, next to the uncorrected PCA
and Harmony:

{% include pbmc_pair.md runs="pca,pca_harmony,scvi,scanvi" %}

scVI mixes the two samples at least as well as Harmony: iLISI 0.65 against 0.47, and the batch-correction aggregate
0.65 against 0.64, with bio conservation about the same (0.50 against 0.52). scANVI mixes as well and keeps the
populations further apart (bio conservation 0.53, the highest of the four), but it was trained on the CellTypist
labels that scib scores it by, so that score does not measure it independently. In both, a group of PBMC10K cells
with mixed labels stays apart from the rest. The two models' 15-NN graphs share under 10% of their neighbours with
the PCA's and 43% with each other: a ten-dimensional latent space learnt from the counts orders each cell's
neighbours differently from fifty principal components of the log-normalised values, even where both keep the same
populations apart. The models train on a GPU, so a rerun moves these numbers a little.

## References

- Lopez, Regier, Cole, Jordan & Yosef 2018, Deep generative modeling for single-cell transcriptomics, *Nature
  Methods* 15:1053, [doi:10.1038/s41592-018-0229-2](https://doi.org/10.1038/s41592-018-0229-2).
- Xu et al. 2021, Probabilistic harmonization and annotation of single-cell transcriptomics data with deep generative
  models, *Molecular Systems Biology* 17:e9620, [doi:10.15252/msb.20209620](https://doi.org/10.15252/msb.20209620).
- Luecken et al. 2022, Benchmarking atlas-level data integration in single-cell genomics, *Nature Methods* 19:41,
  [doi:10.1038/s41592-021-01336-8](https://doi.org/10.1038/s41592-021-01336-8).
