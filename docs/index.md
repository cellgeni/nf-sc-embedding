---
title: Home
nav_order: 1
permalink: /
---

# nf-sc-embedding

nf-sc-embedding computes cell embeddings of scRNA-seq (`gex`), scATAC-seq (`atac`) and multiome AnnData, for single
samples, pooled datasets or both. You list the methods to run, with grids of their parameters; the pipeline
computes each one, draws its UMAP, scores it with [scib-metrics](https://scib-metrics.readthedocs.io/) when a
dataset has several batches, and writes every embedding as a numpy file and in one small AnnData per dataset. Steps
that can use a GPU run on CPU or GPU, chosen per tool.

```
samplesheet ──► ingest ──► datasets ──► routes ──────────► embeddings ──► UMAP + figures
(samples,       (10x →     (per sample,  gex:pca              (.npy and     scib-metrics
 datasets)      AnnData,    pooled,      atac:lsi              a slim        (two or more
                metadata)   split)       atac:spectral         .h5ad)         batches)
runs sheet ─────────────────────────────►  with grids
```

It also starts from embeddings that already exist, from an earlier run or computed elsewhere, and makes their UMAPs,
figures and scores ([Starting from embeddings](guides/from-embeddings.md)). It serves
[nf-metacells](https://github.com/cellgeni/nf-metacells), which reads its `index/embeddings.csv`.

## Quick start

```bash
module load cellgen/nextflow/26.10.7

nextflow run cellgeni/nf-sc-embedding -profile sanger \
    --input samplesheet.csv --runs runs.yml --outdir results
```

`samplesheet.csv` lists the input objects, and `runs.yml` the methods:

```
id,gex
pbmc1,/lustre/scratch124/.../pbmc1/filtered_feature_bc_matrix.h5
pbmc2,/lustre/scratch124/.../pbmc2.h5ad
```

```yaml
- route: gex:pca
  hvg_n_top_genes: [2000, 5000]   # a list is a grid: two runs
```

Each sample gets a folder in `results/` with its embeddings, UMAPs and figures; `results/index/` lists them all.
[Quickstart](quickstart.md) runs a test profile and the PBMC10K example in a few commands.

## Where next

| Page | Read it when |
|---|---|
| [Quickstart](quickstart.md) | You want to see the pipeline run before you prepare your own data |
| [Getting started](getting-started.md) | You are running the pipeline on your data for the first time |
| [How it works](how-it-works.md) | You want to know what datasets, routes, runs and shared tasks are |
| [Datasets](guides/datasets.md) | You want samples on their own, pooled, both, or split by an obs column |
| [Runs and grids](guides/runs.md) | You want to compare methods or parameters |
| [GPU, engines and queues](guides/engines.md) | You want a step on the GPU, or GPU jobs wait too long |
| [Scoring with scib](guides/scib.md) | Your dataset has batches and you want to compare integrations |
| [Starting from embeddings](guides/from-embeddings.md) | You have embeddings already and want their UMAPs and scores |
| [Using the outputs](guides/using-outputs.md) | You want to load an embedding in Python, or pass the results to nf-metacells |
| [Embedding](methods/embedding/index.md), [Normalisation](methods/normalisation/index.md), [Feature selection](methods/selection/index.md), [Batch correction](methods/batch-correction/index.md) | You want to know how a method works and what it gives on PBMC10K |
| [Parameters](reference/parameters.md) | You need every parameter and what it accepts |
| [Outputs](reference/outputs.md) | You want to know what each output file is |
| [Troubleshooting](troubleshooting.md) | A run stopped with an error |
| [Developers](developers/index.md) | You are changing the pipeline or its modules |
| [Changelog](changelog.md) | You want to know what changed between releases |
