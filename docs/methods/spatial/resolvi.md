---
title: ResolVI
parent: Spatial embedding
grand_parent: Methods
nav_order: 1
---

# ResolVI
{: .no_toc }

ResolVI (resolved variational inference) is a generative model of the counts of imaging-based spatial transcriptomics
(Xenium, MERFISH, CosMx). Segmentation draws each cell's outline, and the molecules inside it become its counts, but
some of those molecules belong to a neighbouring cell or to no cell. ResolVI models each cell's counts as its own
expression plus what leaked in from its spatial neighbours and the background, so its latent space describes the
cell's own state. It is used where segmentation errors blur cell types into each other, for example markers of one
type showing up in the cells beside it.

1. TOC
{:toc}

## At a glance

| Route | `gex:resolvi` |
|---|---|
| Input | the counts (every gene by default); the coordinates in `obsm[--spatial_key]`, within each `--slice_key` section |
| CPU | scvi-tools 1.5 `scvi.external.RESOLVI`, with Pyro and PyTorch |
| GPU | the same, on CUDA (the default: `auto`) |
| Output | `X_<run>`, cells × `resolvi_n_latent`; the model in `models/tasks/` |
| Deterministic | on the same hardware and software, given the seed |

## How it works

Each cell $$n$$ has a latent position $$z_n$$ and a library size $$\ell_n$$, and a decoder turns $$z_n$$ and the
cell's batch into its true expression $$\rho_n$$, a proportion per gene, as in [scVI](../embedding/scvi.md). The
observed counts mix three sources, in proportions $$\pi_n$$ drawn per cell from a Dirichlet distribution:

$$
x_{ng} \sim \operatorname{NB}\Big(\ell_n \big[\pi_{n,\text{own}}\,\rho_{ng}
  + \pi_{n,\text{nbr}} \sum_{j \in N(n)} w_{nj}\,\rho_{jg}
  + \pi_{n,\text{bg}}\,b_g\big],\ \theta_g\Big)
$$

- **own:** the cell's true expression;
- **neighbours:** the true expression of its spatial neighbours $$N(n)$$ (`resolvi_n_neighbors`, the nearest by
  coordinates), weighted by distance $$w_{nj}$$: molecules segmentation gave the wrong cell;
- **background:** an ambient profile $$b$$.

Pyro fits the model by stochastic variational inference, and the encoder's mean of $$z_n$$ is the embedding. Since
the neighbours' share is explained by their own expression, a cell's latent position stops carrying markers of the
cells around it.

## In the pipeline

```yaml
- route: gex:resolvi                # resolvi: every gene's counts, 10 neighbours, 50 epochs
- route: gex:resolvi
  name: resolvi_grid
  resolvi_n_latent: [15, 25]
  resolvi_dispersion: [gene, gene-batch]
```

- **Counts:** `--gex_counts_key`, in every gene unless the run's `select` names a selection (`normalize: none`; a
  normalisation is refused unless a selection on its values follows, as for [scVI](../embedding/scvi.md#in-the-pipeline)).
- **Neighbours per section:** found on the first two columns of `obsm[--spatial_key]`, within each `--slice_key`
  section; the summary's `cross_slice_neighbours` counts those that cross (0). A section needs more cells with counts
  than `resolvi_n_neighbors` + 5.
- **Cells without counts:** ResolVI cannot model them, so they are left out of training and placed at the origin,
  with a warning (`n_empty_cells` in the summary).
- **Batches:** `resolvi_batch_key` (default `--batch_key`; `none` for no batch); a missing column is one batch.
- **Model:** `resolvi_n_latent` (10), `resolvi_n_hidden` (32; the encoder has 128), `resolvi_n_layers` (2),
  `resolvi_dropout_rate` (0.05), `resolvi_dispersion` (`gene` or `gene-batch`), `resolvi_gene_likelihood` (`nb` or
  `poisson`): scvi-tools' defaults.
- **Training:** `resolvi_max_epochs` (50), `resolvi_batch_size` (512) and `resolvi_lr` (0.003), scvi-tools' defaults;
  the seed is `--seed`. Training runs every epoch: ResolVI stops early only when asked, and the pipeline does not ask.
- **Engine:** `resolvi_engine` (`auto`: the GPU).
- **Outputs:** the latent means as `X_<run>`; the model in `models/tasks/<task>/`
  ([Outputs](../../reference/outputs.md#models)).

`examples/runs_resolvi_grid.yml` is a 96-run grid of these parameters, as tic-3970 trained it.

## References

- Ergen and Yosef 2026, ResolVI: addressing noise and bias in spatial transcriptomics, *Nature Methods* 23:2003,
  [doi:10.1038/s41592-026-03212-9](https://doi.org/10.1038/s41592-026-03212-9).
- Gayoso et al. 2022, A Python library for probabilistic analysis of single-cell omics data, *Nature
  Biotechnology* 40:163, [doi:10.1038/s41587-021-01206-w](https://doi.org/10.1038/s41587-021-01206-w).
