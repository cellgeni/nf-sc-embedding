---
title: scVIVA
parent: Spatial embedding
grand_parent: Methods
nav_order: 2
---

# scVIVA
{: .no_toc }

scVIVA (scVI with variational inference of the environment) is [scVI](../embedding/scvi.md) with a cell's niche: its
latent space has to explain the cell's own counts and also which cell types surround it and how they are expressed.
Cells of one type then separate by where they live, for example T cells inside a tumour and at its edge, while cells
of different types stay apart. It continues from a scVI run of the same dataset, whose embedding describes the
neighbours' expression.

1. TOC
{:toc}

## At a glance

| Route | `gex:scviva` |
|---|---|
| Input | the counts (every gene by default); the coordinates in `obsm[--spatial_key]`, within each `--slice_key` section; the labels in `scviva_label_key` (default `--label_key`); the scVI step's embedding |
| CPU | scvi-tools 1.5 `scvi.external.SCVIVA`, with PyTorch |
| GPU | the same, on CUDA (the default: `auto`) |
| Output | `X_<run>`, cells × `scviva_n_latent`; its scVI model and its own in `models/tasks/` |
| Deterministic | on the same hardware and software, given the seed |

## How it works

Each cell's niche is its `scviva_k_nn` nearest cells in its section. scVIVA computes two descriptions of it:

- **composition** $$\alpha_n$$: the share of each cell type among the niche's cells;
- **expression** $$\eta_{n,t}$$: for each type $$t$$ present, the mean of those neighbours' scVI embeddings.

One encoder gives the cell its latent position $$z_n$$ from its own counts, and three decoders reconstruct from it its
counts, as in scVI, its niche's composition (a Dirichlet likelihood) and its niche's expression (a Gaussian
likelihood per type). Training maximises the sum, so $$z_n$$ holds what the cell is and what surrounds it. The
encoder's mean of $$z_n$$ is the embedding.

## In the pipeline

```yaml
- route: gex:scvi                   # scvi
  normalize: none
  select: none
- route: gex:scviva                 # scviva: continues scvi's model, with the celltype labels' niches
  normalize: none
  select: none
```

- **Its scVI step:** a `gex:scviva` run has the steps `scvi` → `scviva` after its normalisation and selection, whose
  `scvi_*` parameters are scVI's ([scVI](../embedding/scvi.md#in-the-pipeline)): a `gex:scvi` run with the same steps
  and values shares that task. scVIVA reads its embedding as the neighbours' expression, and the counts in the same
  genes.
- **Labels:** `scviva_label_key` (default `--label_key`), which must be an obs column. Cells without a value form one
  more type, `unlabelled`, with a warning; the summary counts them (`n_unlabelled`).
- **Niches per section:** found on the first two columns of `obsm[--spatial_key]`, within each `--slice_key` section
  (scVIVA's `sample_key`); the summary's `cross_slice_neighbours` counts those that cross (0). A section needs more
  than `scviva_k_nn` cells.
- **Batches:** `scviva_batch_key` (default `--batch_key`; `none` for no batch); a missing column is one batch.
- **Model:** `scviva_n_latent` (10), `scviva_n_hidden` (128), `scviva_n_layers` (1) and `scviva_gene_likelihood`
  (`poisson`): scvi-tools' defaults.
- **Training:** scvi-tools' epoch heuristic unless `scviva_max_epochs` is set; the seed is `--seed`.
- **Engine:** `scviva_engine` (`auto`: the GPU), independent of the scVI step's.
- **Outputs:** the latent means as `X_<run>`; the scVIVA model in `models/tasks/<task>/`, next to its scVI model
  ([Outputs](../../reference/outputs.md#models)).

## References

- Levy et al. 2025, scVIVA: a probabilistic framework for representation of cells and their environments in spatial
  transcriptomics, *bioRxiv* (preprint).
- Gayoso et al. 2022, A Python library for probabilistic analysis of single-cell omics data, *Nature
  Biotechnology* 40:163, [doi:10.1038/s41587-021-01206-w](https://doi.org/10.1038/s41587-021-01206-w).
