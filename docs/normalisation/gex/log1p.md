---
title: log1p(total)
parent: gex normalisation
grand_parent: Normalisation
nav_order: 1
---

# log1p(total) and highly variable genes
{: .no_toc }

The `preprocess` step of `gex:pca`: scale each cell's counts to the same total, take $$\log(1 + x)$$, and keep the
genes whose variation is larger than their expression level predicts. It is scanpy's and Seurat's default, and in
benchmarks a shifted logarithm followed by PCA does as well as more elaborate transformations.

1. TOC
{:toc}

## At a glance

| Route | `gex:pca` = `preprocess` → `pca` |
|---|---|
| Input | whole-number RNA counts (`--gex_counts_key`) |
| CPU | scanpy `pp.normalize_total`, `pp.log1p`, `pp.highly_variable_genes` |
| GPU | the same in rapids-singlecell |
| Output | a prepared object: the highly variable genes only, `X` log-normalised, `layers['counts']` their counts |

## How it works

Let $$x_{ig}$$ be the counts of cell $$i$$ in gene $$g$$, and $$t_i = \sum_g x_{ig}$$ the cell's total.

1. **Total-count scaling and log:**
   $$y_{ig} = \log\left(1 + s \, \frac{x_{ig}}{t_i}\right), \quad s = \texttt{normalize\_target\_sum} = 10^4.$$
   Scaling removes the cell's capture depth; the log makes the variance of a gene less dependent on its mean, so
   that highly expressed genes do not dominate. $$s$$ sets the pseudocount's weight: $$10^4$$ (counts per 10,000) is
   scanpy's and Seurat's default.
2. **Highly variable genes:** the `hvg_n_top_genes` genes (default 5,000) that vary most for their mean, by one of
   the flavours below. Most genes vary only by sampling noise, so keeping the others sharpens the embedding and makes
   it cheaper.

| Flavour | On | Measure |
|---|---|---|
| `seurat` (default) | the normalised values | dispersion (variance / mean) of each gene, z-scored within 20 bins of genes of similar mean |
| `cell_ranger` | the normalised values | dispersion, normalised by the median and median absolute deviation of its bin; bins are percentiles of the mean |
| `seurat_v3` | the counts | variance of the counts standardised by a loess fit of log variance against log mean, clipped at $$\sqrt{n}$$ |
| `seurat_v3_paper` | the counts | as `seurat_v3`, with batches ranked as the Seurat v3 paper does |

With `hvg_batch_key`, genes are selected within each batch and merged: the flavours on normalised values rank genes
by how many batches select them, the `seurat_v3` ones by their median rank across batches. A gene variable only
because batches differ is then less likely to be kept.

## In the pipeline

| Parameter | Default | |
|---|---|---|
| `normalize_target_sum` | 10,000 | $$s$$, the total each cell is scaled to |
| `hvg_flavor` | `seurat` | `seurat`, `cell_ranger`, `seurat_v3` or `seurat_v3_paper` |
| `hvg_n_top_genes` | 5,000 | genes kept |
| `hvg_batch_key` | none | obs column: select within each batch, then merge |
| `gex_counts_key` | `X` | where the counts are |
| `preprocess_engine` | `auto` (CPU) | `cpu` or `gpu` |

- **Genes without counts are left out before the selection**, as scanpy's `recipe_zheng17` does. `cell_ranger`'s
  percentile bins fail when more than 10% of the genes have no counts, as in most raw 10x matrices (PBMC10K: 7,079 of
  36,601), and skew its lowest bin below that. On the objects checked, leaving them out changed at most 4 genes of
  2,000–5,000 for `seurat` and `seurat_v3`.
- **Counts are checked:** values that are not whole numbers are refused.
- **The prepared object keeps only the selected genes**, with their counts in `layers['counts']` for the steps that
  need counts. Routes that agree on every preprocessing parameter share the task.

## On PBMC10K

The three flavours, each with 5,000 genes and the same PCA. From the left: `pca` (seurat), `pca_cell_ranger` and
`pca_seurat_v3`.

{% include pbmc10k.md modality="gex" runs="pca,pca_cell_ranger,pca_seurat_v3" compare=true %}

The three selections give the same large groups: B cells, myeloid cells, NK cells and a continuum of T cells. They
differ in the small ones. `seurat_v3`, which ranks genes on the counts, separates the DC2 and the non-classical
monocytes from the classical monocytes most clearly. `seurat` splits the classical monocytes into two islands, and
`cell_ranger` puts the DC2 and pDCs on one strand next to them. The step runtimes depend more on the node than on the
flavour.

## References

- Satija, Farrell, Gennert, Schier & Regev 2015, Spatial reconstruction of single-cell gene expression data,
  *Nature Biotechnology* 33:495, [doi:10.1038/nbt.3192](https://doi.org/10.1038/nbt.3192) (`seurat`).
- Zheng et al. 2017, Massively parallel digital transcriptional profiling of single cells, *Nature Communications*
  8:14049, [doi:10.1038/ncomms14049](https://doi.org/10.1038/ncomms14049) (`cell_ranger`).
- Stuart et al. 2019, Comprehensive integration of single-cell data, *Cell* 177:1888,
  [doi:10.1016/j.cell.2019.05.031](https://doi.org/10.1016/j.cell.2019.05.031) (`seurat_v3`).
- Ahlmann-Eltze & Huber 2023, Comparison of transformations for single-cell RNA-seq data, *Nature Methods* 20:665,
  [doi:10.1038/s41592-023-01814-1](https://doi.org/10.1038/s41592-023-01814-1).
- Source: [`scanpy_preprocess.py`](https://github.com/cellgeni/nf-sc-embedding/blob/main/modules/cellgeni/scanpy/preprocess/resources/usr/bin/scanpy_preprocess.py).
