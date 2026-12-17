# Using nf-sc-embedding

## Datasets: per sample, pooled, or both

A *dataset* is a set of cells the embeddings are computed on. The samplesheet's `dataset` column groups rows.

| Goal | Samplesheet |
|---|---|
| Per input file (e.g. nf-metacells without integration, per-sample QC) | rows without `dataset`: each sample is its own dataset |
| Pooled and integrated (nf-metacells with integration, clustering, visualisation) | every row has `dataset=atlas`: one dataset of all cells |
| Both in one run | each sample listed twice: once with `dataset` empty, once with `dataset=atlas` |
| One whole-dataset object | one row; add `split_by=<obs column>` to get one dataset per value instead |

- **Ingest runs once per sample `id`,** whatever the number of datasets it is in, so a sample's rows must name the
  same files.
- **10x inputs are converted to AnnData** with adata-cli. RNA features are named by gene id, with the symbols in
  `var['gene_symbols']`; `--plot_color_by` takes either. A row's `metadata` CSV is joined to obs.
- **`--barcode_delimiter _`** renames barcodes to `<barcode>_<id>`, so samples that share barcodes can be pooled.
  The original names stay in obs `original_obs_names` (`--original_names_key`), which the metadata is matched to.
  Pooling objects with duplicate cell names fails.
- **Pooled datasets** are concatenated with adata-cli (`--concat_join outer|inner` for differing features).
- **The batch column** `--batch_key` (default `sample`) gets the samplesheet ids, unless every pooled object
  already has that column; then theirs is kept.
- **A dataset with a single batch value** gets no scib scores.
- **Each dataset gets an output folder** ([output.md](output.md)): `gex/` or `atac/` first when the samplesheet has
  both, then the dataset's name (with a folder per value when split), and the samples under `samples/` when any row
  names a dataset. `samples` and `index` cannot be dataset or sample names.

## Runs

A *route* is a chain of steps; a *run* is a route with one set of parameters on one dataset.

| Route | Steps |
|---|---|
| `gex:pca` | normalise total counts → log1p → highly variable genes → PCA |
| `atac:lsi` | snapATAC2 feature selection → TF-IDF (muon's formula) → truncated SVD |
| `atac:spectral` | snapATAC2 feature selection → spectral embedding |

The two ATAC routes start with the same step: the 100,000 most accessible features (`--select_n_features`) after
leaving out the 0.5% most and least accessible (`--select_filter_upper_quantile`, `--select_filter_lower_quantile`).
Runs that select with the same parameters share one selection task. LSI's TF-IDF divides each count by the cell's
counts over every feature, as Signac does, and the SVD is of the selected features. To use every feature with counts,
set both quantiles to 0 and `select_n_features` at least to the number of features.

The runs sheet (`--runs runs.yml`, YAML or JSON, required) lists the runs, one route per entry. An entry runs on
every dataset of its modality, with the pipeline parameters (`--pca_n_comps`, `--hvg_n_top_genes`, `--lsi_n_comps`,
…) for the keys it leaves out. The schema is `assets/schema_runs.json`; [examples/runs.yml](../examples/runs.yml) is
a commented example.

```yaml
- route: gex:pca                  # required
  name: pca_hvg                   # optional: the run name (default: the route's step, e.g. pca)
  datasets: [atlas, 'S*']         # optional: glob patterns of dataset names (default: every dataset)
  hvg_n_top_genes: [2000, 5000]   # a list is a grid axis
  pca_n_comps: [30, 50]
  pca_scale: true                 # a scalar is fixed
  pca_engine: gpu                 # engines can be set per entry, e.g. to compare CPU and GPU
```

- **Keys** are the pipeline parameters a route reads. A key the route does not read is an error, so typos are
  caught.
- **Missing keys** take the pipeline parameter of the same name.
- **Grids:** the entry above runs four times (`pca_hvg-01` … `pca_hvg-04`); `index/runs.csv` maps each name to its
  values. Names never contain parameter values.
- **Two entries may not produce the same run name.** Give them a `name`.
- **The runs sheet and the samplesheet name the same modalities.** A route with no data, or a samplesheet modality
  with no route, stops the run at launch.
- **Shared steps run once:** a step runs once per dataset for each distinct set of values of its parameters and of
  the steps before it. Above, the four runs share two preprocessing tasks (one per `hvg_n_top_genes`).
- **The log lists every run** and its tasks before any work starts.

## Compute engine

`--engine cpu|gpu|auto` (default `auto`) sets where GPU-capable steps run. The per-tool parameters
`--preprocess_engine`, `--pca_engine`, `--lsi_engine`, `--spectral_engine`, `--umap_engine` and `--scib_engine`
override it, and so does a runs-sheet entry.

| Step | auto | GPU path |
|---|---|---|
| preprocess, pca | CPU | rapids-singlecell |
| lsi | GPU | CuPy |
| spectral | GPU | CuPy port of snapATAC2's cosine algorithm (cosine only, no Nystrom sampling) |
| umap | GPU | rapids-singlecell |
| scib | GPU | jax |
| selectfeatures, plots | CPU only | — |

- **Queue wait:** on the Sanger farm a GPU job waits 12 minutes to over 2 hours in the `gpu` queue, and longer when
  it holds thousands of jobs. For small data, `--engine cpu` is often faster end to end.
- **LSI at scale:** on CPU, ARPACK's sparse products use the task's CPUs. 115,503 cells × 2.3M peaks (1.35e9
  non-zeros) took 40–50 minutes on 8 CPUs, depending on the node, and 27 GB of memory. On a GPU (an L40S) the same
  LSI took 76 s and gave the same embedding (every component's correlation with the CPU one is 1.0).
- **Spectral at scale:** on the same cells and 500,000 selected peaks, snapATAC2 took 11 minutes and 34 GB of memory
  (it uses one CPU), and the GPU port 51 s on an L40S. The two embeddings are the same (eigenvalues to 1e-8, every
  component's correlation 1.0), and so are their scib scores.
- **GPU queues:** use `gpu` (the default), `tiger22-inference` or `cub22-inference`. The last two forward GPU tasks
  to the tiger22 and cub22 GPU clusters and need cost code `s4690`:

  ```bash
  nextflow run cellgeni/nf-sc-embedding -profile sanger --gpu_queue tiger22-inference --costcode s4690 ...
  ```

  CPU tasks stay on the farm's own queues. Check the queues before choosing (`bqueues gpu tiger22-inference
  cub22-inference`): on 2026-12-08 `gpu` held about 3,600 pending jobs, `tiger22-inference` was running 272 job
  slots, and `cub22-inference` was running one job and started none of ours in 1.5 h (tic-4101 saw it idle too).
  `tiger22-inference` runs on NVIDIA L40S GPUs (46 GB); on the night of 2026-12-09 it started our jobs within a
  minute.
- **GPU requests:** `-profile sanger` asks for `gmem=--gpu_gmem` (default 40000 MB, which keeps RAPIDS jobs off the
  V100s), 8000 MB more on each retry.
- **GPU paths refuse matrices** with 2^31 or more non-zeros: cuSPARSE indexes with int32.

## Figures

With `--umap` (default on), every run gets a UMAP (a kNN graph on its embedding, `--umap_n_neighbors`,
`--umap_min_dist`). Each dataset gets one PNG per run and colour, and, with two or more runs, one comparison per
colour with a panel per run.

- **`--plot_color_by`** lists obs columns and genes, comma-separated, as scanpy's `color` argument. Genes are drawn as
  log-normalised expression.
- **The default colours** are the batch column (when a dataset has two or more batches) and `--label_key`
  (default `celltype`).
- **A key a dataset lacks** is skipped with a warning.
- **Other scanpy options** (`--legend-loc`, `--size`, …) go through the plot module's `ext.args` in a config file;
  see "Tool arguments" below.

## scib-metrics

`--scib` scores every run of every dataset with two or more batches, with the cell labels in `--label_key`
(default `celltype`):
- bio conservation: isolated labels, k-means NMI and ARI, silhouette label, cLISI;
- batch correction: BRAS, iLISI, kBET, graph connectivity, PCR comparison.

Only the cells with a label (a value that is neither missing nor blank) are scored. If those cells are all in one
batch, they get the bio-conservation metrics only. If no cell has a label, or the column is missing, every cell gets
the metrics that need no labels: iLISI, kBET over all cells (`KBET (global)`; scib-metrics' kBET is per label) and
PCR comparison. A table then has no Total, which needs both kinds. Each score's JSON summary (in the work directory)
records how many cells had a label (`n_labelled`).

How it is run:
- **Version:** scib-metrics 0.6.3 (see docs/architecture.md for why not 0.5.7).
- **Baseline:** PCR comparison scores each run against an unintegrated baseline: `gex:pca` or `atac:lsi` with the
  pipeline's parameters. It is a hidden reference, computed only for the datasets scib scores, and not a run: it has
  no figures and no row in the tables. A run with the same parameters shares its tasks, so nothing is computed twice.
  Its names, `pca_baseline` and `lsi_baseline`, are reserved.
- **Subsample:** `--scib_fraction` scores a stratified, seeded subsample, the same cells for every run.
  tic-4101 used 0.2 for 1.3M cells.
- **Engine:** scib defaults to the GPU (`auto`). A GPU task whose jax falls back to the CPU fails rather than run
  silently on the CPU.
- **Noise:** kBET is not reproducible: two runs on the same embedding gave 0.462 and 0.489. The other metrics agree
  to within 1e-4 between runs, and between CPU and GPU.
- **Outputs:** the table holds the raw metrics and the unscaled aggregates (Total = 0.6 × Bio + 0.4 × Batch). The
  figure is scib-metrics' results table of the same unscaled values (a plain table when the dataset has one run).
  It is not min-max scaled: with a few runs, scaling shows every metric as 0 or 1.

## Starting from existing embeddings

`--embeddings sheet.csv`, in place of `--input` and `--runs`, starts from embeddings that already exist, from an
earlier run or computed elsewhere, and makes the UMAPs, figures, scib scores (with `--scib`), slim objects and numpy
files as a full run does:

```bash
nextflow run cellgeni/nf-sc-embedding -profile sanger --embeddings results/index/embeddings.csv --scib \
    --outdir results-scib
```

Each row is one embedding:

| Column | |
|---|---|
| `dataset` | `<name>.<modality>`, e.g. `atlas.gex` (a split part: `pbmc.D1.gex`) |
| `modality` | `gex` or `atac` |
| `run` | the embedding's name in the outputs: letters, digits, `_` or `-` |
| `key` | its obsm entry in `embeddings` |
| `embeddings` | an `.h5ad` file or `.zarr` store holding that entry: only the cell names and the entry are read |
| `adata` | the dataset's counts object, with the obs columns (`--batch_key`, `--label_key`) |
| `route` | optional: how it was made, as `index/embeddings.csv` says it; default `external` |
| `dir` | optional: the dataset's folder under `--outdir`; default its name, with each `.` a level |

A previous run's `index/embeddings.csv` is such a sheet; its other columns are ignored:

```csv
dataset,modality,run,key,embeddings,adata
atlas.gex,gex,scvi,X_scvi,/path/atlas_scvi.h5ad,/path/atlas.h5ad
atlas.gex,gex,pca,X_pca,/path/atlas.h5ad,/path/atlas.h5ad
```

- **Cells:** an embedding holds every cell of its counts object, matched by name (in any order). A row whose
  embedding lacks some cells, or holds cells the counts object lacks, stops the run.
- **Checks:** a dataset has one counts object and one folder, its runs have different names (`pca_baseline` and
  `lsi_baseline` are reserved), and two datasets never share a folder; every problem is listed before any task runs.
- **scib:** the baseline is computed from each counts object with the pipeline's parameters, as in a full run, so
  give the same `--hvg_*`, `--pca_*` or `--select_*`/`--lsi_*` settings to score as that run did.
- **UMAPs** are computed again from the embeddings, with `--umap_*`; the counts objects are read where they are,
  never copied (docs/output.md, "Starting from embeddings").

## Tool arguments

The pipeline builds each step's arguments from its parameters. To pass an option the pipeline does not expose, set
`ext.args` for the process in a config file (`-c my.config`). It replaces the pipeline's arguments for that step,
so repeat the ones you want to keep:

```groovy
process {
    withName: '.*:SCANPY_PLOTEMBEDDING' {
        ext.args = "--color 'celltype,sample' --dpi 300 --point-size 4"
    }
}
```

`ext.prefix` likewise replaces output names.

## Large data

- **Memory:** steps that load a count matrix ask for 8 GB plus a number of bytes per value it stores, and more on each
  retry. The values are counted without loading the matrix (`nnz` in each dataset's summary). LSI of 115,503 cells ×
  2.3M peaks (1.35e9 values) asks for 58 GB and peaked at 37 GB; a request by file size asked for 178 GB.
- **Pooling:** adata-cli streams one input at a time.
- **Scoring at scale:** score a fraction of the cells (`--scib_fraction`) and keep scib on the GPU.
