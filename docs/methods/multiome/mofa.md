---
title: MOFA+
parent: Modality integration
grand_parent: Methods
nav_order: 2
---

# MOFA+
{: .no_toc }

MOFA+ (multi-omics factor analysis) explains several matrices measured on the same cells by a few factors they share.
Each factor is a value per cell with a weight per feature in each modality: a factor active in both modalities
captures a programme seen in the RNA and the chromatin together, one active in one modality a programme only it
sees. The factors, one column each, are the cells' embedding. It is a linear model fitted by variational inference,
with priors that switch off factors and weights the data do not need.

1. TOC
{:toc}

## At a glance

| Route | `multiome:mofa`, with `gex_run` and `atac_run` |
|---|---|
| Input | the matrices the two runs' embeddings read, in their features: by default the log-normalised highly variable genes and the TF-IDF of the most accessible peaks |
| CPU | mofapy2 0.7, through muon's `tl.mofa` |
| GPU | none (mofapy2's CuPy mode is not used) |
| Output | `X_<run>`, cells × `mofa_n_factors`; the variance each factor explains in each modality, in the step's summary |

## How it works

Let $$Y^{(m)}$$ be modality $$m$$'s matrix (cells × features), centred per feature. MOFA+ models it as

$$Y^{(m)} = Z \, W^{(m)\top} + \varepsilon^{(m)}, \qquad \varepsilon^{(m)}_{if} \sim \mathcal{N}(0, 1/\tau^{(m)}_f),$$

with $$Z$$ the factors (cells × $$K$$), shared by the modalities, $$W^{(m)}$$ each modality's weights (features ×
$$K$$), and $$\tau^{(m)}_f$$ a noise precision per feature.

- **Priors on the weights:** an automatic relevance determination (ARD) prior per modality and factor lets a factor
  vanish in a modality that does not need it, and a spike-and-slab prior per weight makes the weights sparse, so each
  factor is driven by a subset of genes or peaks.
- **Fitting:** variational inference maximises the evidence lower bound (ELBO) of the model, updating the factors,
  the weights and the precisions in turn, until the ELBO stops improving.
- **Variance explained:** for factor $$k$$ and modality $$m$$,
  $$R^2_{m,k} = 1 - \sum_{i,f} (y^{(m)}_{if} - z_{ik} w^{(m)}_{fk})^2 / \sum_{i,f} (y^{(m)}_{if})^2$$, which says
  which modality each factor describes.

**Why the matrices, not the embeddings.** MOFA+ is itself a factor analysis: given two embeddings, it would factor
factors. It reads what the runs' embeddings read, so a run's choice of genes, peaks and normalisation carries over.
Both matrices enter as Gaussian, after their normalisation: MOFA+'s Bernoulli and Poisson likelihoods would read
counts, but the pipeline keeps the normalisation in the runs.

**Its cost:** mofapy2 holds both matrices dense, in float32, with copies: about 17 bytes per cell and feature. On
PBMC10K's 10,849 cells, 5,000 genes and 100,000 peaks (4.6 GB as one dense matrix) it peaked at 19.7 GB and took
8 h 16 min to converge, keeping 1.3 of its 8 CPUs busy on average: mofapy2's updates run mostly on one core.

{: .warning }
MOFA+ is not recommended for large datasets: 100,000 cells with 5,000 genes and 100,000 peaks would need about
180 GB, and its time grows with the cells times the features too. Use fewer peaks (`accessible_n_features` in the
atac run) or another method.

## In the pipeline

```yaml
- route: gex:pca
- route: atac:lsi
- route: multiome:mofa
  gex_run: pca
  atac_run: lsi
```

- **Inputs:** each run's processed matrix (`processed/tasks/<task>.h5ad`: the log-normalised, selected genes; the
  TF-IDF of the selected peaks), or its counts when the run normalises nothing, in the features its embedding read
  (the selection's mask when it selected on the counts). Regressed residuals count as the gex run's matrix. The
  runs' integration steps are not read: MOFA+ starts from the matrices.
- **Model:** Gaussian likelihoods, features centred and not scaled (MOFA+'s defaults), one group of cells. Training
  stops when the ELBO converges (mofapy2's `fast` convergence mode) or after 1,000 iterations.
- **The factors** are the embedding, `X_<run>`; the step's summary lists the variance each factor explains in each
  modality, in percent (`variance_explained_pct`). The trained model is not published.
- **Parameters:**

| Parameter | Default | |
|---|---|---|
| `gex_run`, `atac_run` | (required) | the runs whose matrices it reads |
| `mofa_n_factors` | 10 | factors, the embedding's dimensions |
| `seed` | 4 | mofapy2's initialisation |

## On PBMC10K

The `mofa` run, from the matrices of the `pca` and `lsi` runs: 5,000 genes and 100,000 peaks.

{% include pbmc10k.md modality="multiome" runs="mofa" %}

## References

- Argelaguet et al. 2020, MOFA+: a statistical framework for comprehensive integration of multi-modal single-cell
  data, *Genome Biology* 21:111, [doi:10.1186/s13059-020-02015-1](https://doi.org/10.1186/s13059-020-02015-1).
- Argelaguet et al. 2018, Multi-Omics Factor Analysis: a framework for unsupervised integration of multi-omics data
  sets, *Molecular Systems Biology* 14:e8124, [doi:10.15252/msb.20178124](https://doi.org/10.15252/msb.20178124).
- Bredikhin et al. 2022, MUON: multimodal omics analysis framework, *Genome Biology* 23:42,
  [doi:10.1186/s13059-021-02577-8](https://doi.org/10.1186/s13059-021-02577-8).
- Source: [`mofapy2_mofa.py`](https://github.com/cellgeni/nf-sc-embedding/blob/main/modules/cellgeni/mofapy2/mofa/resources/usr/bin/mofapy2_mofa.py).
