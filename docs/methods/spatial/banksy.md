---
title: BANKSY
parent: Spatial embedding
grand_parent: Methods
nav_order: 3
---

# BANKSY
{: .no_toc }

BANKSY (building aggregates with a neighbourhood kernel and spatial yardstick) puts each cell's expression beside the
mean expression of its spatial neighbours and how that expression changes across them, then takes principal
components of the whole. One parameter, $$\lambda$$, sets the neighbourhood's weight: small, and the embedding
separates cell types, sharpened by their surroundings; large, and it separates tissue domains. It needs no training
and no GPU.

1. TOC
{:toc}

## At a glance

| Route | `gex:banksy` |
|---|---|
| Input | the log-normalised expression (every gene by default); the coordinates in `obsm[--spatial_key]`, within each `--slice_key` section |
| CPU | pybanksy 1.3 `initialize_banksy` and `generate_banksy_matrix`, then scikit-learn's PCA |
| GPU | none |
| Output | `X_<run>`, cells × `banksy_n_comps` |
| Deterministic | yes, given the seed |

## How it works

For each cell $$n$$, with $$x_n$$ its expression and $$N_k(n)$$ its `banksy_k_geom` nearest cells:

- **neighbourhood mean** $$m_n = \sum_{j \in N_k(n)} w_{nj}\, x_j$$, with Gaussian weights of the distance that sum to
  one;
- **azimuthal Gabor filter** (AGF, `banksy_max_m` 1): $$g_n = \big|\sum_{j} w_{nj}\, e^{i\phi_{nj}} (x_j - \bar
  x_{N(n)})\big|$$ over its $$2k$$ nearest cells, with $$\phi_{nj}$$ the angle to neighbour $$j$$: large where
  expression changes across the neighbourhood, at the edge of a domain.

Each block is z-scored per gene and weighted, then the blocks are joined:

$$
B_n = \Big[\sqrt{1-\lambda}\; x_n,\ \sqrt{\tfrac{2\lambda}{3}}\; m_n,\ \sqrt{\tfrac{\lambda}{3}}\; g_n\Big]
$$

for `banksy_max_m` 1 (with 0, $$\sqrt{\lambda}\; m_n$$ alone). The embedding is the first `banksy_n_comps` principal
components of $$B$$. The authors recommend $$\lambda = 0.2$$ for cell types and $$0.8$$ for domains.

{: .warning }
The BANKSY matrix is dense, cells × three times the genes, in float64, with copies: 100,000 cells of a 500-gene
panel take about 1.2 GB per copy, and 100,000 cells of 18,000 genes 43 GB. Select genes first on whole-transcriptome
data.

## In the pipeline

```yaml
- route: gex:banksy                 # banksy: lambda 0.2, cell types
- route: gex:banksy
  name: banksy_domains
  banksy_lambda: 0.8
```

- **Input:** the log-normalised expression (`log1pnorm`, the route's default), in every gene unless the run's `select`
  names a selection.
- **Neighbours per section:** pybanksy finds neighbours among all the cells it is given, so the pipeline first moves
  each `--slice_key` section clear of the others along x: every cell's neighbours are cells of its own section, and
  the summary's `cross_slice_neighbours` counts those that cross (0). A section needs more than `banksy_k_geom` ×
  (`banksy_max_m` + 1) cells.
- **Parameters:** `banksy_lambda` (0.2), `banksy_k_geom` (15), `banksy_max_m` (1) and `banksy_n_comps` (20), the
  authors' defaults; neighbours are weighted by `scaled_gaussian`, pybanksy's default. The PCA's seed is `--seed`.
- **Memory:** 8 GB plus 64 bytes per stored value of the counts (`conf/modules.config`), a first estimate, to be
  measured on real data.

## References

- Singhal et al. 2024, BANKSY unifies cell typing and tissue domain segmentation for scalable spatial omics data
  analysis, *Nature Genetics* 56:431,
  [doi:10.1038/s41588-024-01664-3](https://doi.org/10.1038/s41588-024-01664-3).
