---
title: scANVI
parent: Embedding
grand_parent: Methods
nav_order: 6
---

# scANVI
{: .no_toc }

scANVI (single-cell annotation using variational inference) is scVI with cell-type labels. Its latent space is
organised by a label as well as by the counts: cells of the same type are drawn together whatever their batch, and
cells without a label are placed, and their label predicted, from those that have one. It starts from a trained
[scVI](scvi.md) model and continues its training with the labels, so it is used where some or all cells are
annotated and the batches must be integrated without losing the annotated types.

1. TOC
{:toc}

## At a glance

| Route | `gex:scanvi` |
|---|---|
| Input | the run's scVI model and its counts; the labels in `scanvi_label_key` (default `--label_key`), with unlabelled cells allowed |
| CPU | scvi-tools 1.5 `SCANVI.from_scvi_model`, with PyTorch |
| GPU | the same, on CUDA (the default: `auto`) |
| Output | `X_<run>`, cells × `scvi_n_latent`; both models in `models/tasks/` |
| Deterministic | on the same hardware and software, given the seed |

## How it works

scANVI adds a label $$c_n$$ to scVI's generative model. The cell's latent position $$z_n$$ is drawn from a mixture
whose component is its label:

1. $$c_n \sim \operatorname{Categorical}(\pi)$$, then a label-specific latent $$u_n \sim \mathcal{N}(0, I)$$ and
   $$z_n \sim \mathcal{N}(\mu_{c_n}(u_n), \sigma^2_{c_n}(u_n))$$;
2. the counts follow from $$z_n$$, the batch and the library size as in scVI.

Training maximises the evidence lower bound of the labelled cells, with $$c_n$$ observed, and of the unlabelled
ones, with $$c_n$$ summed over, plus a classification loss on the labelled cells, so the encoder learns to predict a
label from the counts. A cell's predicted label is the classifier's most likely one.

**Why it integrates well:** the labels tell the model which cells should meet. In the scib benchmark of Luecken et
al. 2022 it ranked among the best methods on complex tasks, with the caveat that its bio-conservation scores, which
compare the embedding with the same labels, are not independent of them.

## In the pipeline

```yaml
- route: gex:scvi                   # scvi
- route: gex:scanvi                 # scanvi: continues scvi's model, with the celltype labels
- route: gex:scanvi
  name: scanvi_long
  scanvi_max_epochs: 20
```

- **Its scVI model:** a `gex:scanvi` run has the steps `log1pnorm` → `hvg` → `scvi` → `scanvi`. Its `scvi` step reads
  the `scvi_*` parameters, so a `gex:scvi` run with the same values shares the model, and the scANVI run continues
  it rather than training another ([scVI](scvi.md#in-the-pipeline) has those parameters).
- **Labels:** `scanvi_label_key` (default `--label_key`). Cells without a value, missing or empty, are kept as
  unlabelled; the summary counts the labelled cells and labels, and the share of labelled cells whose predicted
  label is their own.
- **Training:** scvi-tools' defaults for a pretrained model: its epoch heuristic divided by 3, between 2 and 10
  epochs, unless `scanvi_max_epochs` is set. The seed is `--seed`.
- **Engine:** `scanvi_engine` (`auto`: the GPU), independent of the scVI step's.
- **Outputs:** the latent means as `X_<run>`; the scANVI model in `models/tasks/<task>/`, next to its scVI model
  ([Outputs](../../reference/outputs.md#models)). The predicted labels are not written: load the model to get them.

## On PBMC10K

scANVI from the scVI run's model, with the CellTypist labels the figures are coloured by: its clusters follow those
labels by construction.

{% include pbmc10k.md modality="gex" runs="scvi,scanvi" %}

In ten epochs, scANVI separates the T-cell subsets further than scVI: the effector-memory cytotoxic and the MAIT
cells form a group beside the helper T cells, and the naive cytotoxic cells sit at one edge. That separation comes
from the labels; it is not evidence that the expression separates them.

## References

- Xu et al. 2021, Probabilistic harmonization and annotation of single-cell transcriptomics data with deep generative
  models, *Molecular Systems Biology* 17:e9620, [doi:10.15252/msb.20209620](https://doi.org/10.15252/msb.20209620).
- Luecken et al. 2022, Benchmarking atlas-level data integration in single-cell genomics, *Nature Methods* 19:41,
  [doi:10.1038/s41592-021-01336-8](https://doi.org/10.1038/s41592-021-01336-8).
- Gayoso et al. 2022, A Python library for probabilistic analysis of single-cell omics data, *Nature
  Biotechnology* 40:163, [doi:10.1038/s41587-021-01206-w](https://doi.org/10.1038/s41587-021-01206-w).
