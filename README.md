# nf-sc-embedding

Cell embeddings of scRNA-seq, scATAC-seq and multiome AnnData, for single samples or pooled datasets, with
hyperparameter grids, UMAP figures and [scib-metrics](https://scib-metrics.readthedocs.io/) scores. Every
GPU-capable step runs on CPU or GPU, chosen per tool.

It serves [nf-metacells](https://github.com/cellgeni/nf-metacells): `embeddings.csv` gives, for every run, a counts
object and an embedding of the same cells.

| Modality | Routes (first release) | Later |
|---|---|---|
| rna | `pca` (normalise → log1p → highly variable genes → PCA) | `pca_regress`, `+harmony`, `nmf`, `scvi`, `resolvi` |
| atac | `lsi` (feature selection → TF-IDF → SVD), `spectral` (feature selection → snapATAC2 spectral), sharing one selection | `+harmony`, `peakvi` |

Design and roadmap: [docs/architecture.md](docs/architecture.md). Usage: [docs/usage.md](docs/usage.md).
Outputs: [docs/output.md](docs/output.md).

## Quick start (Sanger farm)

```bash
module load cellgen/nextflow/26.10.7
nextflow run cellgeni/nf-sc-embedding -profile sanger \
    --input samplesheet.csv --runs runs.yml --outdir results
```

`-profile sanger` submits to LSF, runs in Singularity with the shared image cache, and sends GPU tasks to the `gpu`
queue. Elsewhere, use `-profile docker`, `singularity` or `apptainer` with your own executor settings.

## Samplesheet

```csv
id,dataset,rna,atac,metadata,split_by
S1,,/path/S1_gex.h5ad,/path/S1_atac.h5ad,,
S2,,/path/S2/filtered_feature_bc_matrix.h5,,,
S1,atlas,/path/S1_gex.h5ad,,,
S2,atlas,/path/S2/filtered_feature_bc_matrix.h5,,,
```

- **One row is one input object per modality.** `rna` and `atac` take an `.h5ad` or `.zarr` store, a 10x `.h5` file
  or a 10x mtx folder.
- **`dataset` groups rows.** Rows that share it are pooled into one dataset. A row without one is a dataset of its
  own. A sample may appear in several datasets: the example computes S1 and S2 on their own and pooled as `atlas`.
- **`metadata`** is an optional CSV of cell annotations with a `barcode` column (and `sample_id`, when one file serves
  several samples).
- **`split_by`** cuts a one-row dataset into one dataset per value of an obs column.
- **Examples of every input file** (samplesheet, runs sheet, cell metadata), explained: [examples/](examples/README.md).

## Choosing runs

The runs sheet (`--runs`, YAML or JSON) lists the routes to run, one entry each:

```yaml
- route: rna:pca
  hvg_n_top_genes: [2000, 5000]   # a list is a grid axis
  pca_n_comps: 50                 # a scalar is fixed
- route: atac:lsi
  name: lsi_wide
  datasets: [atlas]               # only these datasets (glob patterns)
  lsi_n_comps: [30, 50]
```

- **An entry runs on every dataset of its modality,** unless `datasets` limits it. A key it leaves out takes the
  pipeline parameter of the same name.
- **Grids:** each entry runs the cartesian product of its lists, as runs `<name>-01`, `<name>-02`, …. `runs.csv`
  maps each run to its parameters.
- **Shared steps run once:** runs that resolve a step, and the steps before it, to the same values share that task.

## Main parameters

| Parameter | Default | |
|---|---|---|
| `--input` | | Samplesheet |
| `--runs` | | Runs sheet: routes, with grids |
| `--batch_key` | `sample` | Batch column; pooling fills it with the samplesheet ids unless every object has it |
| `--label_key` | `celltype` | Cell labels for scib and plots |
| `--barcode_delimiter` | | Make barcodes unique per sample (`<barcode><delimiter><id>`) before pooling |
| `--original_names_key` | `original_obs_names` | obs column that keeps the original cell names when `--barcode_delimiter` renames them |
| `--engine` | `auto` | `cpu`, `gpu` or `auto`; per tool `--preprocess_engine`, `--pca_engine`, `--lsi_engine`, `--spectral_engine`, `--umap_engine`, `--scib_engine` |
| `--plot`, `--plot_color_by` | `true` | UMAP of every run, coloured by obs columns and genes, by id or symbol (scanpy's `color`) |
| `--scib`, `--scib_fraction` | `false`, `1.0` | scib-metrics for datasets with two or more batches |
| `--assemble` | `false` | One object per dataset with every run's embedding and UMAP |

`nextflow run cellgeni/nf-sc-embedding --help` lists them all; `--help <parameter>` explains one.

## Outputs

```
results/
  datasets.csv  runs.csv  embeddings.csv  scib.csv  assembled.csv  pipeline_info/
  <dataset>/embeddings/<run>.h5ad, <run>.json    slim embeddings: cell names + obsm['X_<step>']
  <dataset>/umap/<run>.h5ad
  <dataset>/plots/<run>.<colour>.png, compare.<colour>.png
  <dataset>/scib/<dataset>.scib.csv, <dataset>.scib.svg
```

A dataset is `<name>.<modality>`, for example `atlas.rna`. See [docs/output.md](docs/output.md).

## Test profiles

Run from the repository root (the test samplesheets use paths relative to it):

```bash
nextflow run . -profile test,docker          # two RNA samples on their own and pooled
nextflow run . -profile test_atac,docker     # ATAC: LSI and spectral
nextflow run . -profile test_paired,docker   # RNA + ATAC of one sample, with metadata, assembled
nextflow run . -profile test_10x,docker      # 10x .h5 (multiome) and mtx inputs
nextflow run . -profile test_split,docker    # one object split by an obs column
nextflow run . -profile test_grid,docker     # a runs sheet with a grid and a dataset filter
nextflow run . -profile test_scib,docker     # scib-metrics on the pooled dataset
```

Use `-profile <test>,sanger` on the farm.
