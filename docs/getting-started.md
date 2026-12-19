---
title: Getting started
nav_order: 3
---

# Getting started
{: .no_toc }

From your own AnnData or 10x files to embeddings, UMAPs and figures, on the Sanger farm.

1. TOC
{:toc}

## Requirements

- **Nextflow 26.10 or later** (`module load cellgen/nextflow/26.10.7` on the farm). The pipeline uses Nextflow's
  strict syntax, typed records and output block.
- **Containers:** `-profile sanger` runs every task in Singularity with the shared image cache in
  `/nfs/cellgeni/singularity/images/`. Elsewhere, use `-profile docker`, `singularity` or `apptainer`, with your own
  executor settings.
- **Inputs:** RNA and ATAC count matrices as `.h5ad` or `.zarr` stores, 10x `.h5` files (Cell Ranger, Cell Ranger
  ARC) or 10x mtx folders. RNA counts must be whole numbers; the pipeline never assumes `X` holds counts if they
  are somewhere else (`--gex_counts_key`, `--atac_counts_key`).
- **GPU (optional):** LSI, the spectral embedding, UMAP and scib run on a GPU by default when one is offered. On the
  farm, `-profile sanger` sends those tasks to the `gpu` queue. To keep everything on CPUs, add `--engine cpu`
  ([GPU, engines and queues](guides/engines.md)).

## 1. The samplesheet

One row per input object, with an `id` and the file of each modality:

```
id,dataset,gex,atac,metadata
S1,,/lustre/.../S1/filtered_feature_bc_matrix.h5,/lustre/.../S1/filtered_feature_bc_matrix.h5,/lustre/.../cells.csv
S2,,/lustre/.../S2_gex.h5ad,,
S1,atlas,/lustre/.../S1/filtered_feature_bc_matrix.h5,,/lustre/.../cells.csv
S2,atlas,/lustre/.../S2_gex.h5ad,,
```

- **A row without `dataset` is a dataset of its own,** named by its `id`. Rows that share a `dataset` are pooled:
  above, `S1` and `S2` are embedded on their own and together, as `atlas`.
- **A multiome `.h5` file goes in both columns:** the pipeline reads the gene counts for `gex` and the peak counts
  for `atac`. By default a multiome dataset's two modalities are embedded on the cells they share, side by side;
  `--multiome_mode independent` embeds each on all of its own cells instead, and `all` does both
  ([Datasets](guides/datasets.md#multiome-datasets)).
- **`metadata`** is an optional CSV of cell annotations, matched to the cell names by its `barcode` column. Cell
  types in a `celltype` column colour the figures and serve scib. Cells without a row are dropped.

Every column is described in [Samplesheet](reference/samplesheet.md); [Datasets](guides/datasets.md) shows how to
pool, split and rename cells.

## 2. The runs sheet

A YAML (or JSON) list of the embeddings to compute, one entry per route:

```yaml
- route: gex:pca                  # log-normalise, highly variable genes, PCA
- route: gex:pca
  name: pca_grid
  hvg_n_top_genes: [2000, 5000]   # a list is a grid axis: 2 x 2 = 4 runs, pca_grid-01 to pca_grid-04
  pca_n_comps: [30, 50]
- route: atac:lsi                 # most accessible peaks, TF-IDF, SVD
- route: atac:spectral            # the same peaks and TF-IDF, spectral embedding
```

An entry runs on every dataset of its modality. A parameter it leaves out takes the pipeline's value (`--pca_n_comps`
and so on), and `datasets: [atlas]` limits it to some datasets. Each route normalises and selects features before its
embedding, and `normalize`, `select` and `select_on` change those steps per entry. [Methods](methods/index.md)
explains each step and its parameters; [Runs and grids](guides/runs.md) shows how runs share their steps.

## 3. Run

Nextflow runs as a head job that submits every task to LSF and waits for them, so start it as an LSF job itself.
[`examples/run_pipeline.bsub`](https://github.com/cellgeni/nf-sc-embedding/blob/main/examples/run_pipeline.bsub) is
such a job: copy it next to your sheets, set their names in it, and submit it:

```bash
bsub < run_pipeline.bsub
```

The same as one command:

```bash
bsub -q oversubscribed -n 1 -M 8G -R "select[mem>8G] rusage[mem=8G]" -o nextflow.%J.out \
    nextflow run cellgeni/nf-sc-embedding -r main -profile sanger \
        --input samplesheet.csv --runs runs.yml --outdir results
```

The head job needs little memory but stays alive until the last task ends: the `oversubscribed` queue runs a job for
up to 30 days.

Before any task starts, the log lists every run and the tasks it needs. Runs that agree on a step share its task:

```
7 run(s):
  pca: gex:pca = log1pnorm > hvg-01 > pca-01
  pca_grid-01: gex:pca = log1pnorm > hvg-02 > pca-02
  pca_grid-02: gex:pca = log1pnorm > hvg-02 > pca-03
  pca_grid-03: gex:pca = log1pnorm > hvg-01 > pca-04
  pca_grid-04: gex:pca = log1pnorm > hvg-01 > pca-01
  lsi: atac:lsi = accessible > tfidf > lsi
  spectral: atac:spectral = accessible > tfidf > spectral
```

Every RNA run normalises the same way, so they share one `log1pnorm` task. `pca_grid-04` (5,000 genes, 50
components) is `pca` at the pipeline's defaults, so it reuses `pca`'s tasks, and the two ATAC routes share one feature
selection and one TF-IDF.

If a run stops, fix the cause and add `-resume`: finished tasks are not computed again
([Reruns and -resume](guides/reruns.md)).

## 4. The results

```
results/
  software_versions.yml
  runs.csv               what each run name stands for: its route, steps and every parameter
  index/                 datasets.csv, embeddings.csv, processed.csv (and scib.csv with --scib)
  atlas/                 RNA only: the runs on its cells
    atlas.gex.h5ad                   the counts object
    atlas.gex.embeddings.h5ad        obs, plus every run's embedding (X_<run>), UMAP and t-SNE (X_umap_<run>, X_tsne_<run>)
    obs_names.txt                    the cells, in the row order of every array below
    embeddings/runs/<run>.npy        one array per run, and a listing (embeddings.csv)
    processed/tasks/<task>.h5ad      each matrix an embedding read (normalised, selected), and a listing
    neighbors/connectivities/<run>.npz, distances/<run>.npz   each run's kNN graph, for clustering
    lowdim/umap/<run>.npy, lowdim/tsne/<run>.npy   each run's UMAP and t-SNE, and listings (umap.csv, tsne.csv)
    plots/umap/<colour>.png          every run side by side on its UMAP, per colour (plots/tsne/ on its t-SNE)
    plots/umap/<colour>/<run>.png    one figure per run and colour
  samples/               the samples, under samples/ because a row names a dataset
    S1/                  multiome: the runs of both modalities, on the cells they share
      S1.shared.gex.h5ad             the RNA counts, with every RNA run's embedding, UMAP and t-SNE
      S1.shared.atac.h5ad            the ATAC counts of the same cells, with every ATAC run's
      embeddings/  processed/  neighbors/  lowdim/  plots/
    S2/                  RNA only, as atlas/
```

To load one embedding:

```python
import numpy as np
x = np.load("results/atlas/embeddings/runs/pca.npy")     # cells x components, float32
cells = open("results/atlas/obs_names.txt").read().split()
```

[Using the outputs](guides/using-outputs.md) has more, and [Outputs](reference/outputs.md) describes every file.

## Help

```bash
nextflow run cellgeni/nf-sc-embedding --help                # the main parameters
nextflow run cellgeni/nf-sc-embedding --help pca_n_comps    # one parameter
nextflow run cellgeni/nf-sc-embedding --helpFull            # every parameter
```

[Parameters](reference/parameters.md) lists them all with their defaults.

## When the pipeline refuses the sheets

The samplesheet, the runs sheet and their agreement are checked before any task runs, and every problem is listed
at once:

```
ERROR ~ Sample S1 is listed with different gex files: /lustre/.../S1.h5ad, /lustre/.../S1_v2.h5ad
The samplesheet has atac inputs, but the runs sheet has no atac route
Run lsi_wide: no atac dataset matches 'atlass' in its datasets
```

Each message names the row, run or dataset at fault. Values that break a column's format (an `id` with a `.`, a
path that does not exist, an unknown route or a misspelt parameter) are reported by the schema check, with the row
number. [Troubleshooting](troubleshooting.md) covers the errors of later steps.
