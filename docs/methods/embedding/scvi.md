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

scVI (single-cell variational inference) is a variational autoencoder for RNA counts. An encoder maps each cell's
counts to a distribution over a small latent space; a decoder maps a latent position, the cell's library size and
its batch back to a negative binomial distribution for every gene. Trained on the counts, its latent means are an
embedding that models count noise and depth explicitly and, given the batch, removes it. Its use for integration is
on [scVI integration](../batch-correction/scvi.md); [scANVI](scanvi.md) continues a trained scVI model with labels.

1. TOC
{:toc}

## At a glance

| Route | `gex:scvi` |
|---|---|
| Input | the counts (`gex_counts_key`, whole numbers) of the run's genes: by default the highly variable genes `gex:pca` selects |
| CPU | scvi-tools 1.5 `SCVI`, with PyTorch |
| GPU | the same, on CUDA (the default: `auto`) |
| Output | `X_<run>`, cells × `scvi_n_latent`; the trained model in `models/tasks/<task>/` |
| Deterministic | on the same hardware and software, given the seed |

## How it works

For cell $$n$$ with counts $$x_{ng}$$, batch $$s_n$$ and library size $$\ell_n$$:

1. **Latent variable:** $$z_n \sim \mathcal{N}(0, I)$$, of dimension `n_latent`.
2. **Decoder:** a neural network $$f$$ gives each gene's share of the cell's expression,
   $$\rho_n = \operatorname{softmax}(f(z_n, s_n))$$.
3. **Counts:** $$x_{ng} \sim \operatorname{NB}(\ell_n \rho_{ng}, \theta_g)$$, a negative binomial with a gene-wise
   dispersion $$\theta_g$$, zero-inflated by default (`gene_likelihood: zinb`).
4. **Inference:** an encoder network gives an approximate posterior $$q(z_n \mid x_n, s_n)$$, and training maximises
   the evidence lower bound

   $$\mathcal{L} = \mathbb{E}_{q}\left[\log p(x_n \mid z_n, s_n, \ell_n)\right] - \operatorname{KL}\left(q(z_n \mid x_n, s_n) \,\Vert\, p(z_n)\right)$$

   by stochastic gradient descent on minibatches of cells.

The embedding is the posterior mean of $$z_n$$. Because the decoder is told the batch, the latent space need not
encode it, and cells of the same type from different batches meet.

**Hyperparameters that matter:** `n_latent`, the number of layers and hidden units, the gene likelihood (`nb` or
`zinb`), the number of epochs. tic-4101 compared 36 configurations; the scib ranking changed with the scvi-tools
version (1.1.2 to 1.3.2), so the version is recorded with every run (`software_versions.yml`, and the step's
summary in `embeddings/embeddings.json`).

## In the pipeline

```yaml
- route: gex:pca
- route: gex:scvi                   # log1pnorm > hvg > scvi: the PCA's genes, their counts
- route: gex:scvi
  name: scvi_v3                     # hvg (seurat_v3, within batches) > scvi: selected on the counts
  normalize: none
  hvg_flavor: seurat_v3
  hvg_batch_key: sample
  scvi_n_latent: [10, 30]           # a grid: scvi_v3-01, scvi_v3-02
```

- **What it reads:** the counts of `gex_counts_key`, in the genes of the matrix the step before it wrote (its
  `processed` matrix), or of the selection's mask when the selection ran on the counts. At its defaults it shares
  `gex:pca`'s `log1pnorm` and `hvg` tasks and models the counts of the same genes. scvi-tools' tutorials select with
  `seurat_v3` on the counts within batches, which is `normalize: none`, `hvg_flavor: seurat_v3` and `hvg_batch_key`.
- **A normalisation only for the selection:** scVI never reads normalised values, so a run that normalises without
  selecting on the normalised values is refused (`normalize: none` instead).
- **The counts are checked:** non-integer or negative values stop the task, so a log-normalised `X` is never modelled
  as counts.
- **Covariates:** the batch is `scvi_batch_key` (default `--batch_key`; `none` for no batch), with
  `scvi_categorical_covariate_keys` and `scvi_continuous_covariate_keys` as further obs columns, joined by commas. A
  cell without a value in one of them stops the task.
- **Training:** scvi-tools' defaults, set through the parameters: 1 hidden layer of 128 units, dropout 0.1, 10
  latent dimensions, minibatches of 128 cells, Adam with learning rate 0.001, and scvi-tools' epoch heuristic (400 up
  to 20,000 cells, then 400 × 20,000 / cells) unless `scvi_max_epochs` is set. The seed is `--seed`; DataLoader
  workers are 0.
- **Engines:** `scvi_engine` (`auto`: the GPU). On the Sanger farm a GPU task asks for 10 GB of GPU memory, which
  V100s take too. CPU training uses the task's CPUs and is many times slower.
- **Outputs:** the latent means as `X_<run>`; the model, as scvi-tools saves it, and its training curves
  (`history.csv`) in `models/tasks/<task>/` ([Outputs](../../reference/outputs.md#models)); the step's summary
  (epochs, the final ELBO and reconstruction loss, the device and GPU, the versions) in `embeddings/embeddings.json`.

## On PBMC10K

scVI at its defaults, on the counts of the 5,000 highly variable genes the PCA reads, trained on a GPU:

{% include pbmc10k.md modality="gex" runs="scvi" %}

scVI trained for 400 epochs (its heuristic for 10,849 cells). Its ten dimensions keep the groups the PCA's fifty
do: the B cells, the myeloid cells, the NK cells and the pDCs apart, and the T-cell subsets together in one group.
GPU UMAPs differ between GPU models, so compare runs by their groups rather than their coordinates.

## References

- Lopez, Regier, Cole, Jordan & Yosef 2018, Deep generative modeling for single-cell transcriptomics, *Nature
  Methods* 15:1053, [doi:10.1038/s41592-018-0229-2](https://doi.org/10.1038/s41592-018-0229-2).
- Gayoso et al. 2022, A Python library for probabilistic analysis of single-cell omics data, *Nature
  Biotechnology* 40:163, [doi:10.1038/s41587-021-01206-w](https://doi.org/10.1038/s41587-021-01206-w).
- Kingma & Welling 2014, Auto-encoding variational Bayes, *ICLR*,
  [arXiv:1312.6114](https://arxiv.org/abs/1312.6114).
