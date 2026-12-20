---
title: PeakVI
parent: Embedding
grand_parent: Methods
nav_order: 8
---

# PeakVI
{: .no_toc }

PeakVI is a variational autoencoder for scATAC-seq, scVI's counterpart for chromatin accessibility. It reads each
peak of each cell as open or closed, and models the probability that it is open from a latent position, a
cell-specific factor for the library's depth and quality, and a peak-specific factor. Its latent means are an
embedding that, given the batch, corrects for it inside the model, as scVI does for RNA.

1. TOC
{:toc}

## At a glance

| Route | `atac:peakvi` |
|---|---|
| Input | the counts (`atac_counts_key`) of the run's peaks: by default the most accessible, selected on the counts |
| CPU | scvi-tools 1.5 `PEAKVI`, with PyTorch |
| GPU | the same, on CUDA (the default: `auto`) |
| Output | `X_<run>`, cells × `peakvi_n_latent`; the trained model in `models/tasks/<task>/` |
| Deterministic | on the same hardware and software, given the seed |

## How it works

For cell $$n$$ and peak $$j$$, with $$y_{nj} = 1$$ when the peak holds a count:

$$y_{nj} \sim \operatorname{Bernoulli}\left(\ell_n \, r_j \, f(z_n, s_n)_j\right),$$

where $$z_n$$ is the latent position, $$s_n$$ the batch, $$f$$ the decoder network, $$\ell_n$$ a cell factor (depth and
quality, from its own encoder) and $$r_j$$ a peak factor (how readily the peak is detected). As in scVI, an encoder
gives $$q(z_n \mid y_n, s_n)$$ and training maximises the evidence lower bound.

**Binarised counts:** most counts of a peak in a cell are 1 or 2, and higher ones mostly reflect the peak's width
and copy number; PeakVI reads presence only, so no TF-IDF or log transformation is needed.

**Sizes:** PeakVI's defaults scale with the data: $$\sqrt{\text{peaks}}$$ hidden units (316 for 100,000 peaks) and
$$\sqrt{\text{hidden units}}$$ latent dimensions (17).

## In the pipeline

```yaml
- route: atac:lsi
- route: atac:peakvi                # accessible > peakvi: the LSI's peaks, their counts
- route: atac:peakvi
  name: peakvi_20
  peakvi_n_latent: 20
```

- **What it reads:** the counts of `atac_counts_key` in the run's peaks. Its default steps are `accessible` →
  `peakvi`: the same selection as LSI and the spectral embedding at their defaults, so the three share that task.
  A TF-IDF is never needed, and a run that normalises without selecting on the normalised values is refused.
- **The counts are checked** to be whole numbers; PeakVI binarises them itself.
- **Batch:** `peakvi_batch_key` (default `--batch_key`; `none` for no batch).
- **Training:** scvi-tools' defaults for PeakVI: 10% of the cells held out for validation, and training stops when
  their loss has not improved for 50 epochs, or after `peakvi_max_epochs` (500); learning rate 0.0001. The hidden
  units and latent dimensions follow the sizes above unless `peakvi_n_hidden` or `peakvi_n_latent` is set. The seed is
  `--seed`.
- **Engine:** `peakvi_engine` (`auto`: the GPU). A CPU run on 100,000 peaks takes hours.
- **Outputs:** the latent means as `X_<run>`; the model and `history.csv` in `models/tasks/<task>/`
  ([Outputs](../../reference/outputs.md#models)); the step's summary (epochs run, the final validation ELBO, the
  resolved sizes) in `embeddings/embeddings.json`.

## On PBMC10K

PeakVI on the counts of the 100,000 peaks LSI reads, trained on a GPU, next to LSI:

{% include pbmc10k.md modality="atac" runs="lsi,peakvi" %}

PeakVI's 17 dimensions (its default, from the number of peaks) separate the groups LSI's 50 do: the B cells, the
monocytes with the DC2, the NK cells and the pDCs apart, the T cells together, with the naive cytotoxic T cells to
one side. Early stopping ended its training at epoch 131 of 500.

## References

- Ashuach, Reidenbach, Gayoso & Yosef 2022, PeakVI: a deep generative model for single-cell chromatin accessibility
  analysis, *Cell Reports Methods* 2:100182, [doi:10.1016/j.crmeth.2022.100182](https://doi.org/10.1016/j.crmeth.2022.100182).
- Gayoso et al. 2022, A Python library for probabilistic analysis of single-cell omics data, *Nature
  Biotechnology* 40:163, [doi:10.1038/s41587-021-01206-w](https://doi.org/10.1038/s41587-021-01206-w).
