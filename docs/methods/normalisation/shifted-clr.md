---
title: Shifted CLR
parent: Normalisation
grand_parent: Methods
nav_order: 3
redirect_from:
  - /normalisation/gex/clr/
---

# CLR
{: .no_toc }

{: .planned }
Not in the pipeline yet. This page describes the method; it gains a route, its parameters and its PBMC10K figure
when it is implemented.

The centred log-ratio transform treats each cell's counts as a composition: only the proportions between genes
carry information, not the total. It divides each count by the geometric mean of the cell's counts and takes the
log, so a cell's values sum to zero. Seurat offers it for RNA, and it is the usual normalisation of antibody counts
(CITE-seq).

1. TOC
{:toc}

## At a glance

| Route | none yet |
|---|---|
| Input | whole-number counts |
| Tools | Seurat `NormalizeData(normalization.method = "CLR")`; muon `prot.pp.clr` |
| Output | CLR-transformed values, then highly variable genes and PCA |

## How it works

For cell $$i$$ with counts $$x_{ig}$$ over $$G$$ genes, with a pseudocount of 1:

$$y_{ig} = \log\frac{1 + x_{ig}}{\left(\prod_{h=1}^{G} (1 + x_{ih})\right)^{1/G}} = \log(1 + x_{ig}) - \frac{1}{G} \sum_{h=1}^{G} \log(1 + x_{ih}).$$

The geometric mean is the cell's scale: dividing by it removes depth as total-count scaling does, but is less moved
by a few highly expressed genes. Seurat's version divides by the exponential of the mean log, $$\log(1 + x_{ig} / e^{\bar\ell_i})$$,
which keeps zeros at zero.

- **Across cells or across genes:** for RNA the ratio is taken within each cell (Seurat's `margin = 2`). For
  antibody panels it is often taken within each antibody, across cells (`margin = 1`), because antibodies differ in
  background.
- **Pseudocount:** with sparse RNA data most counts are 0, so the geometric mean is dominated by the pseudocount;
  that is why CLR suits dense panels (antibodies) better than whole transcriptomes.

## References

- Aitchison 1982, The statistical analysis of compositional data, *Journal of the Royal Statistical Society B* 44:139,
  [doi:10.1111/j.2517-6161.1982.tb01195.x](https://doi.org/10.1111/j.2517-6161.1982.tb01195.x).
- Stoeckius et al. 2017, Simultaneous epitope and transcriptome measurement in single cells, *Nature Methods*
  14:865, [doi:10.1038/nmeth.4380](https://doi.org/10.1038/nmeth.4380).
- Hao et al. 2021, Integrated analysis of multimodal single-cell data, *Cell* 184:3573,
  [doi:10.1016/j.cell.2021.04.048](https://doi.org/10.1016/j.cell.2021.04.048).
