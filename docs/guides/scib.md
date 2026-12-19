---
title: Scoring with scib
parent: Guides
nav_order: 4
---

# Scoring with scib
{: .no_toc }

`--scib` scores every run of every dataset with two or more batches, or with cell labels, with
[scib-metrics](https://scib-metrics.readthedocs.io/) 0.6.3: how well each embedding keeps the cell labels apart
(bio conservation) and mixes the batches (batch correction). It also compares the kNN graphs of each folder's runs
with one another, which needs neither labels nor batches.

1. TOC
{:toc}

## Running it

```bash
nextflow run cellgeni/nf-sc-embedding -profile sanger --input samplesheet.csv --runs runs.yml \
    --scib --batch_key sample --label_key celltype
```

- **Batches:** `--batch_key` (default `sample`). Pooling fills it with the samplesheet ids unless every object has it
  already. A dataset with one batch value (a sample on its own, whose object has no such column) gets the
  bio-conservation metrics when its cells have labels, and no scib scores otherwise.
- **Labels:** `--label_key` (default `celltype`), from the objects or from the samplesheet's `metadata` files.
- **A multiome dataset's shared cells** get one table with the runs of both modalities, each scored against its own
  modality's baseline, and the multiome runs, scored against the gex baseline
  ([Modality integration](../methods/multiome/index.md)). The table compares runs on the same labelled cells, so
  both modalities' objects must label the same cells ([Datasets](datasets.md#multiome-datasets)).

## The metrics

| Kind | Metrics |
|---|---|
| Bio conservation | isolated labels, k-means NMI, k-means ARI, silhouette label, cLISI |
| Batch correction | BRAS, iLISI, kBET, graph connectivity, PCR comparison |

Each table has the raw metrics and the unscaled aggregates: Bio conservation, Batch correction, and Total =
0.6 × Bio + 0.4 × Batch, as in Luecken et al. 2022. The figure is scib-metrics' results table of the same values,
not min-max scaled: with a few runs, scaling would show every metric as 0 or 1.

- **Only cells with a label are scored** (neither missing nor blank). If they are all in one batch, the table has
  the bio-conservation metrics only.
- **Without labels** (no cell has one, or the column is missing), every cell gets the metrics that need none:
  iLISI, kBET over all cells (`KBET (global)`: scib-metrics' kBET is per label) and PCR comparison. The table then
  has no Total.

## The baseline

PCR comparison measures how much batch variance an embedding removed, against an unintegrated embedding of the same
cells. The pipeline computes that baseline from the dataset's counts with its own parameters: `gex:pca` for RNA,
`atac:lsi` for ATAC.

- It is a hidden reference, not a run: no figures and no row in the tables. It is computed only on the datasets scib
  scores, the shared cells' two datasets each getting their own.
- A run with the same parameters shares its tasks, so it costs nothing more.
- Its names, `pca_baseline` and `lsi_baseline`, are reserved.

A run that is itself unintegrated (PCA at the defaults) scores 0 on PCR comparison.

## Datasets with one batch

A single sample has nothing to correct, so batch-correction metrics mean nothing there; with labels it still gets
the bio-conservation metrics, which compare its runs on how well they keep the cell types apart. It has no baseline
and no PCR comparison. Without labels, it gets the kNN agreement only.

## kNN agreement

Each folder with two or more runs gets `scib/<folder>.knn_agreement.csv`: for each pair of runs, the mean over cells
of the fraction of a cell's neighbours that the two kNN graphs share,

$$a(A, B) = \frac{1}{n} \sum_i \frac{|N_A(i) \cap N_B(i)|}{\min(|N_A(i)|, |N_B(i)|)},$$

where $$N_A(i)$$ is cell $$i$$'s neighbours in run $$A$$'s graph (`neighbors/distances/<run>.npz`, without the cell
itself). It is 1 on the diagonal and for two runs with the same graph, and near $$k/n$$ for unrelated graphs. It says
which runs agree, not which is right: two runs that agree with each other and not with a third may share a
weakness. The heatmap (`.svg`) shows the same table. A shared folder's table holds the runs of both modalities, on the
same cells.

## Large datasets

- **`--scib_fraction 0.2`** scores a stratified, seeded subsample of the cells: the same cells for every run of a
  dataset. tic-4101 scored 1.3M cells at 0.2.
- **Keep scib on the GPU** (the default with `--engine auto`).

## Noise

kBET is not reproducible: two runs on the same embedding gave 0.462 and 0.489. The other metrics agree to within
1e-4 between runs, and between CPU and GPU. scib-metrics 0.6 changed LISI and graph connectivity from 0.5.7: never
compare scores across those versions.

## Outputs

- `<dataset folder>/scib/<dataset>.scib.csv`: one row per run, with the raw metrics and aggregates (in a shared
  folder, `<name>.shared.scib.csv`, with the runs of both modalities);
- `<dataset folder>/scib/<dataset>.scib.svg`: the results table;
- `<dataset folder>/scib/runs/<run>.csv`: each run's metrics on their own, as they finished;
- `<dataset folder>/scib/<dataset>.knn_agreement.csv` and `.svg`: the kNN agreement of each pair of runs;
- `index/scib.csv` and `index/knn_agreement.csv`: every dataset's tables and figures.

`report.html` shows every folder's tables and figures on one page ([Outputs](../reference/outputs.md#the-report)).

## Scoring embeddings you already have

To score embeddings computed elsewhere (scVI, an earlier run), list them in an embeddings sheet: the
pipeline computes the baseline from the counts and scores them the same way
([Starting from embeddings](from-embeddings.md)).
