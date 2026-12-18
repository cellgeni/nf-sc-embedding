---
title: scVI
parent: Embedding
grand_parent: Methods
nav_order: 5
redirect_from:
  - /embedding/gex/generative/scvi/
---

# scVI
{: .no_toc }

{: .planned }
Not in the pipeline yet: route `gex:scvi`, in the phase after Harmony and NMF. This page describes the method; it
gains its parameters, its PBMC10K figure and its differences from scvi-tools when it is implemented. Its use for
integration is on [scVI integration](../batch-correction/scvi.md).

scVI (single-cell variational inference) is a variational autoencoder for RNA counts. An encoder maps each cell's
counts to a distribution over a small latent space; a decoder maps a latent position, the cell's library size and
its batch back to a negative binomial distribution for every gene. Trained on the counts, its latent means are an
embedding that models count noise and depth explicitly and, given the batch, removes it.

1. TOC
{:toc}

## At a glance

| Route | `gex:scvi` (planned) |
|---|---|
| Input | raw counts of highly variable genes (often `seurat_v3` selected within batches), in `layers['counts']` |
| Tool | scvi-tools `SCVI`, on GPU (CPU training is slow) |
| Output | `obsm['X_scvi']`, cells × `n_latent` (10–30) |
| Deterministic | no: depends on the seed and the hardware |

## How it works

For cell $$n$$ with counts $$x_{ng}$$, batch $$s_n$$ and library size $$\ell_n$$:

1. **Latent variable:** $$z_n \sim \mathcal{N}(0, I)$$, of dimension `n_latent`.
2. **Decoder:** a neural network $$f$$ gives each gene's share of the cell's expression,
   $$\rho_n = \operatorname{softmax}(f(z_n, s_n))$$.
3. **Counts:** $$x_{ng} \sim \operatorname{NB}(\ell_n \rho_{ng}, \theta_g)$$, a negative binomial with a gene-wise
   dispersion $$\theta_g$$ (or zero-inflated, `gene_likelihood: zinb`).
4. **Inference:** an encoder network gives an approximate posterior $$q(z_n \mid x_n, s_n)$$, and training maximises
   the evidence lower bound

   $$\mathcal{L} = \mathbb{E}_{q}\left[\log p(x_n \mid z_n, s_n, \ell_n)\right] - \operatorname{KL}\left(q(z_n \mid x_n, s_n) \,\Vert\, p(z_n)\right)$$

   by stochastic gradient descent on minibatches of cells.

The embedding is the posterior mean of $$z_n$$. Because the decoder is told the batch, the latent space need not
encode it, and cells of the same type from different batches meet.

**Hyperparameters that matter:** `n_latent`, the number of layers and hidden units, the gene likelihood (`nb` or
`zinb`), the number of epochs. tic-4101 compared 36 configurations; the scib ranking changed with the scvi-tools
version (1.1.2 to 1.3.2), so the version is recorded with every run.

## References

- Lopez, Regier, Cole, Jordan & Yosef 2018, Deep generative modeling for single-cell transcriptomics, *Nature
  Methods* 15:1053, [doi:10.1038/s41592-018-0229-2](https://doi.org/10.1038/s41592-018-0229-2).
- Gayoso et al. 2022, A Python library for probabilistic analysis of single-cell omics data, *Nature
  Biotechnology* 40:163, [doi:10.1038/s41587-021-01206-w](https://doi.org/10.1038/s41587-021-01206-w).
- Kingma & Welling 2014, Auto-encoding variational Bayes, *ICLR*,
  [arXiv:1312.6114](https://arxiv.org/abs/1312.6114).
