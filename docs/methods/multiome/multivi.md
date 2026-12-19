---
title: MultiVI
parent: Modality integration
grand_parent: Methods
nav_order: 4
---

# MultiVI
{: .no_toc }

MultiVI is a variational autoencoder of a multiome dataset's two modalities: the RNA counts, modelled as in
[scVI](../embedding/scvi.md), and the ATAC accessibility, modelled as in [PeakVI](../embedding/peakvi.md). Each
modality has its own encoder, and the two latent positions of a cell are combined into one, from which both decoders
reconstruct their modality. Its latent means are one embedding of both modalities, corrected for the batch inside the
model.

1. TOC
{:toc}

## At a glance

| Route | `multiome:multivi`, with `gex_run` and `atac_run` |
|---|---|
| Input | both modalities' counts, in the features the two runs' embeddings read: by default the highly variable genes and the most accessible peaks |
| CPU | scvi-tools 1.5 `MULTIVI`, with PyTorch |
| GPU | the same, on CUDA (the default: `auto`) |
| Output | `X_<run>`, cells × `multivi_n_latent`; the trained model in `models/tasks/<task>/` |
| Deterministic | on the same hardware and software, given the seed |

## How it works

For cell $$n$$, with RNA counts $$x_n$$, binarised accessibility $$y_n$$ and batch $$s_n$$:

1. **Two encoders** give $$q(z^{\text{rna}}_n \mid x_n, s_n)$$ and $$q(z^{\text{atac}}_n \mid y_n, s_n)$$.
2. **One latent position:** for a cell measured in both modalities, $$z_n$$ is the mean of the two; MultiVI also
   accepts cells measured in one modality, which use their one encoder (the pipeline gives it only cells with both).
3. **Two decoders** reconstruct $$x_n$$ under a negative binomial with the cell's library size, as scVI's, and $$y_n$$
   under a Bernoulli with cell and peak factors, as PeakVI's.
4. **Training** maximises the sum of the two modalities' evidence lower bounds, with a penalty that pulls the two
   encoders' posteriors together (a symmetric KL divergence, `Jeffreys`), so that either modality alone would place
   the cell in the same region.

**Sizes:** scvi-tools' defaults scale with the peaks: $$\sqrt{\text{peaks}}$$ hidden units (316 for 100,000 peaks) and
$$\sqrt{\text{hidden units}}$$ latent dimensions (17).

## In the pipeline

```yaml
- route: gex:scvi
- route: atac:peakvi
- route: multiome:multivi           # multivi: the counts of scvi's genes and peakvi's peaks
  gex_run: scvi
  atac_run: peakvi
```

- **Inputs:** the shared cells' gex and atac counts (`gex_counts_key`, `atac_counts_key`), in the features of the
  matrices the two runs' embeddings read (or their selections' masks). Any gex and atac runs can serve: their
  features are what MultiVI takes from them, so `gex_run: pca` and `gex_run: scvi` at their defaults give the same
  genes. Both modalities' counts are checked to be whole numbers.
- **Cells:** the folder's shared cells, which both objects hold in the same order; the task checks it. Gene and peak
  names that clash get `gex:` and `atac:` prefixes inside the model.
- **Batch:** `multivi_batch_key` (default `--batch_key`; `none` for no batch), from the gex object's obs.
- **Training:** scvi-tools' defaults for MultiVI: 10% of the cells held out for validation, early stopping on their
  loss, at most `multivi_max_epochs` (500), learning rate 0.0001. The sizes follow the rule above unless
  `multivi_n_hidden` or `multivi_n_latent` is set. The seed is `--seed`.
- **Engine:** `multivi_engine` (`auto`: the GPU).
- **Outputs:** the latent means as `X_<run>`, in both of the folder's objects; the model and `history.csv` in the
  folder's `models/tasks/<task>/` ([Outputs](../../reference/outputs.md#models)). Loading it needs a MuData of the
  two objects in the run's features, with modalities `rna` and `atac`.

## On PBMC10K

MultiVI from the scVI and PeakVI runs' features, trained on a GPU, on the 10,849 shared cells:

{% include pbmc10k.md modality="multiome" runs="multivi" %}

MultiVI separates the groups both of its inputs do, the B cells, the myeloid cells, the NK cells and the pDCs, and
sets the naive cytotoxic T cells apart from the other T cells, as PeakVI does. Early stopping ended its training at
epoch 229 of 500. The [Multiome](index.md#on-pbmc10k) page shows it beside the `scvi` and `peakvi` runs it reads.

## References

- Ashuach et al. 2023, MultiVI: deep generative model for the integration of multimodal data, *Nature Methods*
  20:1222, [doi:10.1038/s41592-023-01909-9](https://doi.org/10.1038/s41592-023-01909-9).
- Gayoso et al. 2022, A Python library for probabilistic analysis of single-cell omics data, *Nature
  Biotechnology* 40:163, [doi:10.1038/s41587-021-01206-w](https://doi.org/10.1038/s41587-021-01206-w).
