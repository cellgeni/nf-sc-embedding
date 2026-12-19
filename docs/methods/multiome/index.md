---
title: Modality integration
parent: Methods
nav_order: 5
has_children: true
---

# Modality integration
{: .no_toc }

A multiome dataset measures gene expression and chromatin accessibility in the same cells. Each modality has its own
embedding, a PCA of the RNA and an LSI or spectral embedding of the ATAC, and each separates some cell types better
than the other. Modality integration gives the cells one embedding of both, so they have one neighbour graph and one
UMAP that use what each modality knows.

| Method | What it combines | Reads | Output | Route | Status |
|---|---|---|---|---|---|
| [WNN](wnn.md) | the two modalities' neighbourhoods, weighted per cell | a gex run's and an atac run's embeddings | a kNN graph, and its spectral embedding | `multiome:wnn` | in the pipeline (0.3.0) |
| [MOFA+](mofa.md) | the two matrices, through factors they share | the matrices the two runs' embeddings read | factors | `multiome:mofa` | in the pipeline (0.3.0) |
| [Joint spectral](joint-spectral.md) | the two modalities' cosine-similarity graphs, added | the counts, in the two runs' features | eigenvectors | `multiome:spectral` | in the pipeline (0.3.0) |
| [MultiVI](multivi.md) | the two modalities' counts, through one latent space | the counts, in the two runs' features | a latent space | `multiome:multivi` | in the pipeline (0.4.0) |

1. TOC
{:toc}

## Where they run

A multiome route runs on a multiome dataset's **shared cells**: the folder whose gex and atac objects hold the same
cells in the same order, made under `--multiome_mode shared` (the default) or `all`
([Datasets](../../guides/datasets.md#multiome-datasets)). Its runs-sheet entry names the gex run and the atac run it
combines, which must be runs of the same sheet:

```yaml
- route: gex:pca
- route: atac:lsi
- route: multiome:wnn       # wnn: the PCA and the LSI, weighted per cell
  gex_run: pca
  atac_run: lsi
- route: multiome:mofa      # mofa: the matrices the PCA and the LSI read
  gex_run: pca
  atac_run: lsi
```

- **Each method reads a different part of its two runs:** WNN their embeddings, MOFA+ the matrices their embeddings
  read (by default the log-normalised highly variable genes and the TF-IDF of the most accessible peaks), and the
  joint spectral and MultiVI the counts in their features. The two runs' tasks are not repeated: the multiome step
  is one more task, `<name>.shared.gex.<step>`, which reads their outputs.
- **A multiome run has no steps of its own before the embedding:** an entry that sets `normalize`, `select`,
  `select_on`, `regress` or `integrate` is refused. Its gex and atac runs chain theirs.
- **Where it lives:** a multiome run is a run of the folder. Its embedding is in both of the folder's objects
  (`X_<run>`), its files are in the folder's `embeddings/`, `neighbors/` and `umap/`, its figure is with the others,
  and its rows in the listings and in `index/embeddings.csv` name the folder's gex dataset (`<name>.shared.gex`) with
  its route, `multiome:<method>`.
- **Its kNN graph** is WNN's own graph for `multiome:wnn`, and the kNN graph of the embedding for the others, as for
  every run; the UMAP is drawn from it.
- **scib** scores a multiome run with the folder's other runs, against the gex baseline when the folder has two or
  more batches ([Scoring with scib](../../guides/scib.md)).

At launch, the pipeline stops on a multiome entry without `gex_run` or `atac_run`, on one whose `gex_run` is not a
gex run of the sheet (or `atac_run` an atac run), on a multiome route when no dataset has shared cells, and on a
dataset where the multiome run applies but its gex or atac run does not ([Runs sheet](../../reference/runs-sheet.md#multiome-routes)).

## How they differ

| | WNN | MOFA+ | Joint spectral | MultiVI |
|---|---|---|---|---|
| Combines | neighbourhoods | matrices | similarity graphs | counts, through one latent space |
| Modality weights | per cell, learnt | per factor (the variance each explains) | equal | equal (the mean of the two encoders) |
| Linear | no | yes | no | no |
| Batch | the two runs' integration, when they integrate | none (it reads the matrices) | none | in the model (`multivi_batch_key`) |
| Memory | the two embeddings | both matrices dense, with copies: about cells × (genes + peaks) × 17 bytes | sparse | sparse, in minibatches |
| Tool | muon | mofapy2, through muon | snapATAC2 | scvi-tools |
| Engine | CPU | CPU | CPU | GPU (or CPU) |

## On PBMC10K

The four methods on PBMC10K's 10,849 cells, shown with the runs they read: WNN, MOFA+ and the joint spectral
embedding read the `pca` (RNA) and `lsi` (ATAC) runs, MultiVI the `scvi` and `peakvi` runs' features.

{% include pbmc10k.md modality="multiome" runs="wnn,mofa,multispectral,multivi" compare=true %}

Every embedding, of one modality or both, keeps the B cells, the myeloid cells (classical and non-classical
monocytes, DC2) and the pDCs apart, and puts the T-cell subsets in one group, with the NK cells beside or within
it. The four joint methods agree on that. MOFA+ took 8 h on the CPU and the others 3 to 13 min ([MOFA+](mofa.md)
explains its cost).

## References

- Hao et al. 2021, Integrated analysis of multimodal single-cell data, *Cell* 184:3573,
  [doi:10.1016/j.cell.2021.04.048](https://doi.org/10.1016/j.cell.2021.04.048).
- Argelaguet et al. 2020, MOFA+: a statistical framework for comprehensive integration of multi-modal single-cell
  data, *Genome Biology* 21:111, [doi:10.1186/s13059-020-02015-1](https://doi.org/10.1186/s13059-020-02015-1).
- Zhang et al. 2024, SnapATAC2: a fast, scalable and versatile tool for analysis of single-cell omics data,
  *Nature Methods* 21:217, [doi:10.1038/s41592-023-02139-9](https://doi.org/10.1038/s41592-023-02139-9).
- Ashuach et al. 2023, MultiVI: deep generative model for the integration of multimodal data, *Nature Methods*
  20:1222, [doi:10.1038/s41592-023-01909-9](https://doi.org/10.1038/s41592-023-01909-9).
- Bredikhin et al. 2022, MUON: multimodal omics analysis framework, *Genome Biology* 23:42,
  [doi:10.1186/s13059-021-02577-8](https://doi.org/10.1186/s13059-021-02577-8).
