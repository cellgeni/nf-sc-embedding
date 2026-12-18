---
title: TF-IDF
parent: Normalisation
grand_parent: Methods
nav_order: 2
redirect_from:
  - /normalisation/atac/tfidf/
---

# TF-IDF
{: .no_toc }

The `tfidf` step treats cells as documents and peaks as words. It weights each count by how much of the cell's
accessibility it is (term frequency) and by how rare the peak is (inverse document frequency). It is the
normalisation of LSI in Signac, ArchR and muon, and the ATAC routes' default.

1. TOC
{:toc}

## At a glance

| Step | `tfidf` (runs sheet: `normalize: tfidf`) |
|---|---|
| Routes | `atac:lsi` and `atac:spectral` (default: `accessible` → `tfidf` → the embedding) |
| Input | ATAC counts, cells × peaks (or tiles), from `--atac_counts_key` |
| CPU | NumPy, with muon's formula, computed in place |
| GPU | none |
| Output | the TF-IDF matrix (`X`, float32), the selected peaks or every peak; published in `processed/` when an embedding reads it |

## How it works

Let $$x_{ij}$$ be the counts of cell $$i$$ in peak $$j$$, for $$n$$ cells.

1. **Term frequency:** each count divided by the cell's total over every peak, $$t_i = \sum_j x_{ij}$$, scaled
   and log-transformed:
   $$\mathrm{TF}_{ij} = \log\left(1 + s \, \frac{x_{ij}}{t_i}\right), \quad s = \texttt{tfidf\_scale\_factor} = 10^4.$$
   Dividing by $$t_i$$ removes sequencing depth; the log damps the few large counts.
2. **Inverse document frequency:** peaks open in many cells say little about any of them:
   $$\mathrm{IDF}_j = \log\left(1 + \frac{n}{c_j}\right), \quad c_j = \sum_i x_{ij}.$$
3. **TF-IDF:** $$M_{ij} = \mathrm{TF}_{ij} \cdot \mathrm{IDF}_j$$. Zeros stay zeros, so $$M$$ is as sparse as the
   counts, and empty cells and peaks stay empty.

## In the pipeline

| Parameter | Default | |
|---|---|---|
| `tfidf_scale_factor` | 10,000 | $$s$$, the TF scale before the log |
| `atac_counts_key` | `X` | where the counts are |

- **Cell totals are over every peak**, wherever the selection is. With `select_on: counts` (the default) the
  [most accessible peaks](../selection/accessible.md) are chosen first and the step writes only those, as
  Signac does (`RunTFIDF` on every peak, then `RunSVD` on the top ones). With `select_on: normalized` it weights
  every peak, and the selection ranks peaks by their total TF-IDF.
- **In place:** the stored values are scaled where they are, without muon's two products with diagonal matrices,
  which copy the matrix twice; on a GPU those products failed (cuSPARSE ran out of resources) at 1.35e9 stored
  values.
- **`normalize: none`** leaves the step out: the embedding reads the counts of the selected peaks.
- Runs that agree on the step's parameters, and on the steps before it, share its task: LSI and the spectral
  embedding of the same data read one TF-IDF.

**Differences from muon.** The formula is muon's `ac.pp.tfidf` (`log_tf`, `log_idf`), with the cell totals over
every peak; muon divides by the totals of the matrix it is given. Signac's default TF-IDF (method 1) takes the log
of the product, $$\log(1 + s \, x_{ij} / t_i \cdot n / c_j)$$, rather than the product of logs; the embeddings are
close but not identical.

**snapATAC2's weighting.** snapATAC2's spectral embedding weights peaks by $$\log(n / d_j)$$ inside its similarity,
where $$d_j$$ is the number of cells with the peak, without a term frequency. The pipeline's
[spectral embedding](../embedding/spectral.md) weights nothing itself: it embeds the matrix
this step writes.

## References

- Cusanovich et al. 2015, Multiplex single-cell profiling of chromatin accessibility by combinatorial cellular
  indexing, *Science* 348:910, [doi:10.1126/science.aab1601](https://doi.org/10.1126/science.aab1601).
- Stuart, Srivastava, Madad, Lareau & Satija 2021, Single-cell chromatin state analysis with Signac, *Nature
  Methods* 18:1333, [doi:10.1038/s41592-021-01282-5](https://doi.org/10.1038/s41592-021-01282-5).
- Bredikhin, Kats & Stegle 2022, MUON: multimodal omics analysis framework, *Genome Biology* 23:42,
  [doi:10.1186/s13059-021-02577-8](https://doi.org/10.1186/s13059-021-02577-8).
- Source: [`atac_tfidf.py`](https://github.com/cellgeni/nf-sc-embedding/blob/main/modules/cellgeni/atac/tfidf/resources/usr/bin/atac_tfidf.py).
