# Examples

One example of each input file. To make your own, copy one, put your paths and values in, and delete what you
don't need. The examples refer to each other: the runs sheet and metadata files fit the samplesheet's samples.

| File | Given with | What it holds |
|---|---|---|
| [samplesheet.csv](samplesheet.csv) | `--input` | The input objects, and how they make datasets |
| [runs.yml](runs.yml) | `--runs` (optional) | The embeddings to compute, with hyperparameter grids |
| [cells.csv](cells.csv) | the samplesheet's `metadata` column (optional) | Cell annotations for one sample |
| [cell_metadata.csv](cell_metadata.csv) | `--cell_metadata` (optional) | Cell annotations for every sample, in one file |

```bash
nextflow run cellgeni/nf-sc-embedding -profile sanger \
    --input samplesheet.csv --runs runs.yml --outdir results
```

## Samplesheet

```csv
id,dataset,rna,atac,metadata,split_by
S1,,/data/S1/gex.h5ad,/data/S1/atac.h5ad,/data/S1/cells.csv,
S2,,/data/S2/filtered_feature_bc_matrix.h5,/data/S2/filtered_feature_bc_matrix.h5,,
S3,,/data/S3/filtered_feature_bc_matrix,,,
S1,atlas,/data/S1/gex.h5ad,/data/S1/atac.h5ad,/data/S1/cells.csv,
S2,atlas,/data/S2/filtered_feature_bc_matrix.h5,/data/S2/filtered_feature_bc_matrix.h5,,
S3,atlas,/data/S3/filtered_feature_bc_matrix,,,
pbmc,,/data/pbmc/all_donors.h5ad,,,donor
```

A dataset is one set of cells in one modality, named `<dataset>.<modality>`. Every run computes one embedding per
dataset.

| Rows | Input | Datasets |
|---|---|---|
| `S1` | Multiome sample as two `.h5ad` files, with a cell-metadata CSV | `S1.rna`, `S1.atac` |
| `S2` | Multiome sample as one Cell Ranger ARC `.h5` file, given in both columns | `S2.rna`, `S2.atac` |
| `S3` | RNA sample as a 10x mtx folder (`matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz`) | `S3.rna` |
| `S1`, `S2`, `S3` with `dataset` `atlas` | The same samples again, pooled | `atlas.rna` (S1, S2, S3), `atlas.atac` (S1, S2) |
| `pbmc` | One object with every donor's cells | One dataset per value of obs `donor`: `pbmc.D1.rna`, `pbmc.D2.rna`, … |

S3 has no ATAC file, so `atlas.atac` pools only S1 and S2. `donor` is a column of the `pbmc` object's obs, not a
file: the pipeline cuts the object by its values, and embeds each part rather than the whole object.

| Column | Required | Value |
|---|---|---|
| `id` | yes | Sample name: letters, digits, `_` or `-` |
| `dataset` | no | Rows that share it are pooled into one dataset. Empty: the sample is a dataset of its own, named by its `id` |
| `rna` | `rna` or `atac` | `.h5ad` or `.zarr` store, 10x `.h5` file or 10x mtx folder |
| `atac` | `rna` or `atac` | Same formats as `rna` |
| `metadata` | no | CSV of cell annotations to add to obs (see [Cell metadata](#cell-metadata)) |
| `split_by` | no | An obs column: the object is cut into one dataset per value of that column |

- **Each sample is read once,** however many datasets it is in, so all of a sample's rows must name the same files.
- **A row can leave a modality out,** which keeps that modality of the sample out of the row's dataset.
- **An `id` appears at most once per dataset.**
- **`split_by` works only on a dataset of one row.**
- **Paths must exist and have no spaces.** Relative paths are read from the directory you launch Nextflow in.
- **Pooled samples need distinct cell names.** If samples share barcodes, add `--barcode_delimiter _` to rename
  them `<barcode>_<id>`.
- **A single object** needs no samplesheet: `--input data.h5ad --input_modality rna`.

## Runs sheet

Without `--runs`, the pipeline computes `--rna_routes` (default `pca`) and `--atac_routes` (default `lsi`) on every
dataset of their modality, with the pipeline parameters. A runs sheet, in YAML or JSON, sets the runs one entry at a
time instead:

```yaml
- route: rna:pca                  # PCA with the pipeline's parameters: run pca

- route: rna:pca                  # a grid: each list is an axis, 2 x 2 = 4 runs, pca_grid-01 to pca_grid-04
  name: pca_grid
  hvg_n_top_genes: [2000, 5000]
  pca_n_comps: [30, 50]

- route: rna:pca                  # fixed values, on pbmc's donor datasets only
  name: pca_scaled
  datasets: ['pbmc.*']
  pca_scale: true

- route: atac:lsi                 # LSI with the pipeline's parameters: run lsi

- route: atac:spectral            # on the pooled ATAC dataset, on the GPU: run spectral
  datasets: [atlas]
  spectral_n_comps: 20
  spectral_engine: gpu
```

With the example samplesheet, that makes:

| Datasets | Runs |
|---|---|
| `S1.rna`, `S2.rna`, `S3.rna`, `atlas.rna` | `pca`, `pca_grid-01` … `pca_grid-04` |
| `pbmc.D1.rna`, `pbmc.D2.rna`, … | `pca`, `pca_grid-01` … `pca_grid-04`, `pca_scaled` |
| `S1.atac`, `S2.atac` | `lsi` |
| `atlas.atac` | `lsi`, `spectral` |

| Key | Value |
|---|---|
| `route` | Required: `rna:pca`, `atac:lsi` or `atac:spectral` |
| `name` | The run name (letters, digits, `_`). Default: the route without its modality, e.g. `pca` |
| `datasets` | Glob patterns of dataset names (`atlas`, `pbmc.*`, `S?`). Default: every dataset of the route's modality |
| any parameter the route reads | A value is fixed; a list is a grid axis. Left out, it takes the pipeline parameter |

- **A key the route does not read is an error,** so typos are caught before anything runs.
- **Two entries may not make the same run name:** give them each a `name`.
- **Steps shared between runs run once.** Above, the four grid runs need only two preprocessing tasks per dataset,
  one per `hvg_n_top_genes`.
- **`runs.csv`** in the output folder lists every run's parameters.

The parameters each route reads are the `stepParams()` lists in
[workflows/routes.nf](../workflows/routes.nf), and their pipeline defaults are in
`nextflow run cellgeni/nf-sc-embedding --helpFull`. More in
[docs/usage.md](../docs/usage.md#runs).

## Cell metadata

Cell annotations, such as the cell types `--label_key` needs for `--scib`, can be added to obs from a CSV. Each
file has a `barcode` column, matched to the cell names, plus any annotation columns.

[cells.csv](cells.csv) belongs to one sample, given in the samplesheet's `metadata` column:

```csv
barcode,celltype,cluster
AAACCCAAGAAACACT-1,CD4_T,0
AAACCCAAGAAACCAT-1,CD14_Mono,3
```

[cell_metadata.csv](cell_metadata.csv) covers every sample, given with `--cell_metadata`. Its `sample_id` column
says which sample each row belongs to, so samples can share barcodes:

```csv
barcode,sample_id,celltype
AAACCCAAGAAACACT-1,S1,CD4_T
AAACCCAAGAAACACT-1,S2,B
```

- **Cells without a row are dropped.** Give every cell you want to keep a row.
- **Barcodes are matched before `--barcode_delimiter` renames them,** so use the names as they are in the input.
  To match on an obs column instead of the cell names, give `--barcode_column <column>`.
- **A sample's own `metadata` file replaces `--cell_metadata`** for that sample.
- **Without a `sample_id` column,** every row of the file is matched to every sample.
- **A column obs already has** is added as `<column>_metadata`.
