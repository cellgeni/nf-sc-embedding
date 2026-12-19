---
title: Highly variable genes
parent: Feature selection
grand_parent: Methods
nav_order: 1
redirect_from:
  - /selection/gex/hvg/
---

# Highly variable genes
{: .no_toc }

The `hvg` step keeps the genes whose variation is larger than their expression level predicts. Most genes vary only
by sampling noise, so keeping the others sharpens the embedding and makes it cheaper. It is scanpy's and Seurat's
default selection, and `gex:pca`'s.

1. TOC
{:toc}

## At a glance

| Step | `hvg` (runs sheet: `select: hvg`) |
|---|---|
| Routes | `gex:pca` (default: `log1pnorm` → `hvg` → `pca`) |
| Input | whole-number RNA counts (`--gex_counts_key`) and, with `select_on: normalized`, the [log-normalised](../normalisation/log1p.md) matrix |
| CPU | scanpy `pp.highly_variable_genes` |
| GPU | none |
| Output | `select_on: normalized`: the selected genes of the normalised matrix, published in `processed/`; `select_on: counts`: a feature mask |

## How it works

The step keeps the `hvg_n_top_genes` genes (default 5,000) that vary most for their mean, by one of these flavours:

| Flavour | On | Measure |
|---|---|---|
| `seurat` (default) | the normalised values | dispersion (variance / mean) of each gene, z-scored within 20 bins of genes of similar mean |
| `cell_ranger` | the normalised values | dispersion, normalised by the median and median absolute deviation of its bin; bins are percentiles of the mean |
| `seurat_v3` | the counts | variance of the counts standardised by a loess fit of log variance against log mean, clipped at $$\sqrt{n}$$ |
| `seurat_v3_paper` | the counts | as `seurat_v3`, with batches ranked as the Seurat v3 paper does |
| `pearson_residuals` | the counts | variance of the analytic [Pearson residuals](../normalisation/pearson.md) ($$\theta = 100$$, clipped at $$\sqrt{n}$$), scanpy's `experimental.pp.highly_variable_genes` |

With `hvg_batch_key`, genes are selected within each batch and merged: the flavours on normalised values rank genes
by how many batches select them, the count flavours by their median rank across batches. A gene variable only
because batches differ is then less likely to be kept.

## In the pipeline

| Parameter | Default | |
|---|---|---|
| `hvg_flavor` | `seurat` | `seurat`, `cell_ranger`, `seurat_v3`, `seurat_v3_paper` or `pearson_residuals` |
| `hvg_n_top_genes` | 5,000 | genes kept |
| `hvg_batch_key` | none | obs column: select within each batch, then merge |
| `gex_counts_key` | `X` | where the counts are |

- **Where it runs:** after the normalisation by default (`select_on: normalized`), where it reads the normalised
  matrix of every gene and writes the selected genes of it. With `select_on: counts` it runs first and writes a mask
  (every gene, `var['selected']` and the statistics, no cells), and the normalisation writes only the selected genes;
  only the count flavours (`seurat_v3`, `seurat_v3_paper`, `pearson_residuals`) can select there, and a run with
  `seurat` or `cell_ranger` and `select_on: counts` is refused. The count flavours read the counts in either place, so
  both orders give the same genes and the same matrix. The dense normalisations
  ([Pearson residuals](../normalisation/pearson.md), [Shifted CLR](../normalisation/shifted-clr.md)) take the
  selection on the counts only. With `normalize: none`, PCA reads the selected genes' counts.
- **Genes without counts are left out before the selection**, as scanpy's `recipe_zheng17` does. `cell_ranger`'s
  percentile bins fail when more than 10% of the genes have no counts, as in most raw 10x matrices (PBMC10K: 7,079 of
  36,601), and skew its lowest bin below that. On the objects checked, leaving them out changed at most 4 genes of
  2,000–5,000 for `seurat` and `seurat_v3`.
- **Counts are checked:** values that are not whole numbers are refused.
- **The statistics are kept:** the selected genes' `var` holds scanpy's columns (`means`, `dispersions`, … or
  `variances`, `highly_variable_rank`, …), and the mask holds them for every gene.
- Runs that agree on the step's parameters, and on the steps before it, share its task.

## On PBMC10K

The three flavours, each with 5,000 genes and the same PCA. From the left: `pca` (seurat), `pca_cell_ranger` and
`pca_seurat_v3`.

{% include pbmc10k.md modality="gex" runs="pca,pca_cell_ranger,pca_seurat_v3" compare=true %}

The three selections give the same large groups: B cells, myeloid cells, NK cells and a continuum of T cells. They
differ in the myeloid cells. `seurat` sets a smaller group of classical monocytes apart, next to the non-classical
monocytes. `seurat_v3`, which ranks genes on the counts, sets two groups apart, above and below the main one, with the
DC2 at the tip of the lower group. `cell_ranger` puts the DC2 and pDCs on one strand from the classical monocytes,
where the other two keep the pDCs apart. Where such small groups lie is fragile: the same `seurat_v3` PCA computed on
another node differed by at most 0.005 (of values up to 23), and its UMAP put the DC2 and the non-classical monocytes
together, below the classical monocytes. The step runtimes in the table are PCA's; they depend more on the node than
on the flavour.

## References

- Satija, Farrell, Gennert, Schier & Regev 2015, Spatial reconstruction of single-cell gene expression data,
  *Nature Biotechnology* 33:495, [doi:10.1038/nbt.3192](https://doi.org/10.1038/nbt.3192) (`seurat`).
- Zheng et al. 2017, Massively parallel digital transcriptional profiling of single cells, *Nature Communications*
  8:14049, [doi:10.1038/ncomms14049](https://doi.org/10.1038/ncomms14049) (`cell_ranger`).
- Stuart et al. 2019, Comprehensive integration of single-cell data, *Cell* 177:1888,
  [doi:10.1016/j.cell.2019.05.031](https://doi.org/10.1016/j.cell.2019.05.031) (`seurat_v3`).
- Source: [`scanpy_hvg.py`](https://github.com/cellgeni/nf-sc-embedding/blob/main/modules/cellgeni/scanpy/hvg/resources/usr/bin/scanpy_hvg.py).
