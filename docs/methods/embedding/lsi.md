---
title: LSI
parent: Embedding
grand_parent: Methods
nav_order: 2
redirect_from:
  - /embedding/atac/factorization/lsi/
---

# LSI
{: .no_toc }

Latent semantic indexing treats cells as documents and peaks as words. It weights each count by how much of the
cell's accessibility it is (term frequency) and by how rare the peak is (inverse document frequency), then keeps
the leading singular vectors of that matrix. It is the standard embedding of scATAC-seq, in Signac, ArchR and muon.
In the pipeline the weighting is the [TF-IDF](../normalisation/tfidf.md) step, and the `lsi` step is the
SVD of the matrix it is given.

1. TOC
{:toc}

## At a glance

| Route | `atac:lsi` = `accessible` → `tfidf` → `lsi` (default steps) |
|---|---|
| Input | the [TF-IDF](../normalisation/tfidf.md) of the [most accessible peaks](../selection/accessible.md), or the matrix the run's steps write (the counts with `normalize: none`) |
| CPU | truncated SVD by ARPACK (SciPy's `svds`), with multi-threaded sparse products |
| GPU | cupyx's `svds` |
| Output | `obsm['X_lsi']`, cells × `lsi_n_comps`, z-scored per component |
| Deterministic | yes, given the seed (ARPACK's start vector) |

## How it works

Let $$M$$ be the matrix the step reads, cells × selected peaks, for $$n$$ cells: by default the TF-IDF,
$$M_{ij} = \log(1 + s \, x_{ij} / t_i) \cdot \log(1 + n / c_j)$$ ([TF-IDF](../normalisation/tfidf.md)).

1. **Truncated SVD:** $$M \approx U_k \Sigma_k V_k^\top$$, the $$k$$ largest singular values, by ARPACK, without
   centring (centring would make $$M$$ dense).
2. **Embedding:** the left singular vectors $$U_k$$, each component's sign set so that its largest entry is
   positive, then z-scored per component. `uns['lsi']['stdev']` keeps $$\sigma_i / \sqrt{n - 1}$$.

Because each component is z-scored, every component weighs the same in the distances between cells, whatever its
singular value. That is muon's default, and why the number of components matters more than in PCA: trailing
components add as much to the distances as leading ones.

**The first component.** Without centring, the first singular vector follows each cell's overall level of TF-IDF
values, which tracks sequencing depth and fragment quality more than cell type (Signac drops it after checking its
correlation with depth). `lsi_drop_first: true` computes one more component and drops the first.

## In the pipeline

| Parameter | Default | |
|---|---|---|
| `lsi_n_comps` | 50 | components kept (one more is computed with `lsi_drop_first`) |
| `lsi_drop_first` | false | drop the first component |
| `seed` | 4 | ARPACK's start vector |
| `lsi_engine` | `auto` (GPU) | `cpu` or `gpu` |
| `atac_counts_key` | `X` | where the counts are, read when no step before normalises |

The selection's and the TF-IDF's parameters (`accessible_*`, `tfidf_scale_factor`) are part of the run: see
[Accessible features](../selection/accessible.md) and [TF-IDF](../normalisation/tfidf.md).

**Differences from muon.** The TF-IDF step and this one compute muon's `ac.pp.tfidf` (`log_tf`, `log_idf`) followed
by `ac.tl.lsi`, with the cells' totals over every peak and the SVD of the selected ones, as Signac does (`RunTFIDF` on
every peak, `RunSVD` on the top ones); muon divides by the totals of the matrix it is given. On the CPU, the two
steps give exactly the embedding of the single LSI step of earlier releases.

**Speed.** ARPACK spends nearly all its time in sparse matrix–vector products, which SciPy computes on one thread.
The CPU path computes them on every thread of the task (numba), summing each entry in SciPy's order, so the result
is the same: on 115,503 cells × 2.3M peaks, 2 h with SciPy's products and 36–49 min on 8 threads (about 650 ARPACK
iterations). cupyx's `svds` on an L40S took 76 s ([Large data](../../guides/large-data.md)).

## On PBMC10K

`lsi` keeps the first component and `lsi_drop_first` drops it, both with 50 components of the same 100,000 peaks
(of 111,743).

{% include pbmc10k.md modality="atac" runs="lsi,lsi_drop_first" %}

The first component of `lsi` correlates with the cells' log total counts at 0.96; with it dropped, no component
correlates above 0.14. Both runs separate the same cell types: on PBMC10K, keeping the depth component rearranges
the groups rather than merging them. Where depth differs between samples or cell types, it can do more harm.

## References

- Cusanovich et al. 2015, Multiplex single-cell profiling of chromatin accessibility by combinatorial cellular
  indexing, *Science* 348:910, [doi:10.1126/science.aab1601](https://doi.org/10.1126/science.aab1601).
- Stuart, Srivastava, Madad, Lareau & Satija 2021, Single-cell chromatin state analysis with Signac, *Nature
  Methods* 18:1333, [doi:10.1038/s41592-021-01282-5](https://doi.org/10.1038/s41592-021-01282-5).
- Granja et al. 2021, ArchR is a scalable software package for integrative single-cell chromatin accessibility
  analysis, *Nature Genetics* 53:403, [doi:10.1038/s41588-021-00790-6](https://doi.org/10.1038/s41588-021-00790-6).
- Bredikhin, Kats & Stegle 2022, MUON: multimodal omics analysis framework, *Genome Biology* 23:42,
  [doi:10.1186/s13059-021-02577-8](https://doi.org/10.1186/s13059-021-02577-8).
- Source: [`atac_lsi.py`](https://github.com/cellgeni/nf-sc-embedding/blob/main/modules/cellgeni/atac/lsi/resources/usr/bin/atac_lsi.py)
  (CPU), [`cupy_lsi.py`](https://github.com/cellgeni/nf-sc-embedding/blob/main/modules/cellgeni/cupy/lsi/resources/usr/bin/cupy_lsi.py)
  (GPU).
