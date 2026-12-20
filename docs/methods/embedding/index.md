---
title: Embedding
parent: Methods
nav_order: 3
has_children: true
redirect_from:
  - /embedding/
  - /embedding/atac/
  - /embedding/atac/factorization/
  - /embedding/gex/
  - /embedding/gex/factorization/
  - /embedding/gex/generative/
---

# Embedding
{: .no_toc }

An embedding gives each cell a short vector, tens of numbers instead of tens of thousands of counts, so that cells
of the same type lie close together. Everything after it (the neighbour graph, clustering, UMAP, metacells,
integration scores) works on those vectors.

| Method | Kind | Routes | Status |
|---|---|---|---|
| [PCA](pca.md) | factorization | `gex:pca` | in the pipeline |
| [LSI](lsi.md) | factorization | `atac:lsi` | in the pipeline |
| [Spectral](spectral.md) | factorization | `atac:spectral` | in the pipeline for ATAC; planned for RNA |
| [NMF](nmf.md) | factorization | none yet | planned (`gex:nmf`) |
| [scVI](scvi.md) | generative model | `gex:scvi` | in the pipeline (0.4.0) |
| [scANVI](scanvi.md) | generative model, with labels | `gex:scanvi` | in the pipeline (0.4.0) |
| [biVI](bivi.md) | generative model, of unspliced and spliced counts | `gex:bivi` | in the pipeline (unreleased) |
| [PeakVI](peakvi.md) | generative model | `atac:peakvi` | in the pipeline (0.4.0) |

Spatial data has methods of its own, which read the cells' coordinates too: [Spatial embedding](../spatial/index.md).
The steps before the embedding have pages of their own: [Normalisation](../normalisation/index.md) and
[Feature selection](../selection/index.md). Batch effects are corrected before, inside or after the embedding:
[Batch correction](../batch-correction/index.md).

1. TOC
{:toc}

## Factorization

A factorization writes the cells × features matrix, after a transformation, as a product of a few factors: cells ×
components times components × features. It is fast, deterministic up to sign, and linear.

| Method | Factors | Constraint |
|---|---|---|
| [PCA](pca.md) | orthogonal, ordered by variance | none |
| [LSI](lsi.md) | orthogonal, ordered by singular value (a truncated SVD) | none |
| [NMF](nmf.md) | non-negative | $$W, H \ge 0$$ |
| [Spectral](spectral.md) | eigenvectors of a cell-similarity graph | a graph, not the matrix itself |

PCA, LSI and NMF approximate the matrix $$X$$ (cells × features) by a product $$W H$$ of a cells × $$k$$ matrix, the
embedding, and a $$k$$ × features matrix, the loadings or programmes. A spectral embedding factors a graph of cell
similarities built from $$X$$ instead.

Each reads the matrix the steps before it write: by default the [log-normalised](../normalisation/log1p.md)
expression of the [highly variable genes](../selection/hvg.md) for RNA, and the [TF-IDF](../normalisation/tfidf.md)
of the [most accessible peaks](../selection/accessible.md) for ATAC. Runs that agree on those steps share their
tasks.

## Generative models

A generative model describes how the counts could have been produced: each cell has a position in a small latent
space, and a decoder turns that position, the cell's sequencing depth and its batch into the expected count of every
gene, under a count distribution (negative binomial, or zero-inflated). Fitting the model to the counts gives each
cell its latent position, which is the embedding.

They work on raw counts, so they need no log transformation, and they correct batches by giving the decoder the
batch: the latent space then holds what the batch does not explain. The price is training (minutes to hours on a
GPU) and results that depend on the seed and the hardware.

| Method | Data | Distribution | Route |
|---|---|---|---|
| [scVI](scvi.md) | RNA counts | (zero-inflated) negative binomial | `gex:scvi` |
| [scANVI](scanvi.md) | RNA counts and cell labels | as scVI, with a label per mixture component | `gex:scanvi` |
| [biVI](bivi.md) | each gene's unspliced and spliced RNA counts | a model of transcription: bursty, extrinsic (bivariate negative binomial) or constitutive (Poisson) | `gex:bivi` |
| [PeakVI](peakvi.md) | ATAC accessibility, binarised | Bernoulli | `atac:peakvi` |
| [MultiVI](../multiome/multivi.md) | both, on the same cells | both | `multiome:multivi` |

The pipeline trains them with scvi-tools, on the GPU by default, and reads the counts in the features the steps
before them select: by default the genes `gex:pca` reads and the peaks `atac:lsi` reads. Each trained model is
published with its run ([Outputs](../../reference/outputs.md#models)).

## ATAC

ATAC matrices (cells × peaks, or cells × genomic tiles, read from `--atac_counts_key`) are much sparser than RNA
ones: a few per cent of a cell's peaks hold a count, and most counts are 1 or 2. They have hundreds of thousands to
millions of features, so the methods weight features by their rarity and work on the most accessible ones.

LSI and the spectral embedding at their defaults read the same selection and the same TF-IDF, so a runs sheet with
both runs those steps once per dataset. The runs sheet's `normalize`, `select` and `select_on` change them per run
([Feature selection](../selection/index.md#before-or-after-the-normalisation)): `select_on: normalized` selects
peaks by their total TF-IDF, `select: none` keeps every peak, and `normalize: none` embeds the counts.

### On PBMC10K

The three ATAC runs side by side: LSI with its first component kept and dropped, and the spectral embedding, all of
the same TF-IDF of the same 100,000 peaks.

{% include pbmc10k.md modality="atac" runs="lsi,lsi_drop_first,spectral" compare=true %}

From accessibility alone, all three separate what the RNA separates: B cells, the myeloid cells (classical and
non-classical monocytes, DC2, pDC), NK cells and the T cells. Within the T cells, the cytotoxic subsets (naive
cytotoxic, MAIT, effector memory) and the helper subsets fall to different sides of one group. The spectral
embedding kept 44 of its 50 eigenvectors: the others had negative eigenvalues.

## References

- Zhang et al. 2024, SnapATAC2: a fast, scalable and versatile tool for analysis of single-cell omics data,
  *Nature Methods* 21:217, [doi:10.1038/s41592-023-02139-9](https://doi.org/10.1038/s41592-023-02139-9).
