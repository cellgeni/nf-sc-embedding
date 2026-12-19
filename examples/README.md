# Examples

One example of each input file. To make your own, copy one, put your paths and values in, and delete what you
don't need. The examples refer to each other: the runs sheet and metadata files fit the samplesheet's samples.

| File | Given with | What it holds |
|---|---|---|
| [samplesheet.csv](samplesheet.csv) | `--input` | The input objects, and how they make datasets |
| [runs.yml](runs.yml) | `--runs` | The embeddings to compute, with hyperparameter grids |
| [runs_scvi_grid.yml](runs_scvi_grid.yml) | `--runs` | tic-4101's 36 scVI configurations as one grid |
| [runs_resolvi_grid.yml](runs_resolvi_grid.yml) | `--runs` | tic-3970's 96 ResolVI configurations as one grid, for spatial data |
| [cells.csv](cells.csv) | the samplesheet's `metadata` column (optional) | Cell annotations for one sample |
| [cell_metadata.csv](cell_metadata.csv) | the samplesheet's `metadata` column (optional) | Cell annotations for several samples, in one file |
| [req85978_samplesheet.csv](req85978_samplesheet.csv), [req85978_runs.yml](req85978_runs.yml), [req85978.config](req85978.config) | `-c req85978.config` | A real run on the Sanger farm (below) |
| [run_pipeline.bsub](run_pipeline.bsub) | `bsub < run_pipeline.bsub` | The pipeline as an LSF job on the Sanger farm, with the sheets above |

```bash
nextflow run cellgeni/nf-sc-embedding -profile sanger \
    --input samplesheet.csv --runs runs.yml --multiome_mode all --outdir results
```

`--multiome_mode all` because `atlas` is multiome but S3 gives it RNA only: under the default, `shared`, that stops
the launch. With `all`, S3 is left out of `atlas`'s shared cells (with a warning) and each modality also runs on its
own cells.

## Samplesheet

```csv
id,dataset,gex,atac,metadata,split_by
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
| `S1` | Multiome sample as two `.h5ad` files, with a cell-metadata CSV | `S1.gex`, `S1.atac` |
| `S2` | Multiome sample as one Cell Ranger ARC `.h5` file, given in both columns | `S2.gex`, `S2.atac` |
| `S3` | RNA sample as a 10x mtx folder (`matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz`) | `S3.gex` |
| `S1`, `S2`, `S3` with `dataset` `atlas` | The same samples again, pooled | `atlas.gex` (S1, S2, S3), `atlas.atac` (S1, S2) |
| `pbmc` | One object with every donor's cells | One dataset per value of obs `donor`: `pbmc.D1.gex`, `pbmc.D2.gex`, … |

S3 has no ATAC file, so `atlas.atac` pools only S1 and S2. S1, S2 and `atlas` are multiome, so with
`--multiome_mode all` each also gets two datasets of the cells its RNA and ATAC share: `S1.shared.gex` and
`S1.shared.atac`, and the same for S2 and `atlas` (S1 and S2 only). `donor` is a column of the `pbmc` object's obs, not a
file: the pipeline cuts the object by its values, and embeds each part rather than the whole object.

| Column | Required | Value |
|---|---|---|
| `id` | yes | Sample name: letters, digits, `_` or `-` |
| `dataset` | no | Rows that share it are pooled into one dataset. Empty: the sample is a dataset of its own, named by its `id` |
| `gex` | `gex` or `atac` | `.h5ad` or `.zarr` store, 10x `.h5` file or 10x mtx folder |
| `atac` | `gex` or `atac` | Same formats as `gex` |
| `metadata` | no | CSV of cell annotations to add to obs (see [Cell metadata](#cell-metadata)) |
| `split_by` | no | An obs column: the object is cut into one dataset per value of that column |

- **Each sample is read once,** however many datasets it is in, so all of a sample's rows must name the same files.
- **A row can leave a modality out,** which keeps that modality of the sample out of the row's dataset.
- **An `id` appears at most once per dataset.**
- **`split_by` works only on a dataset of one row.**
- **Paths must exist and have no spaces.** Relative paths are read from the directory you launch Nextflow in.
- **Pooled samples need distinct cell names.** If samples share barcodes, add `--barcode_delimiter _` to rename
  them `<barcode>_<id>`.

## Runs sheet

The runs sheet, in YAML or JSON, sets the runs one entry at a time. An entry runs on every dataset of its modality,
with the pipeline parameters for the keys it leaves out:

```yaml
- route: gex:pca                  # PCA with the pipeline's parameters: run pca

- route: gex:pca                  # a grid: each list is an axis, 2 x 2 = 4 runs, pca_grid-01 to pca_grid-04
  name: pca_grid
  hvg_n_top_genes: [2000, 5000]
  pca_n_comps: [30, 50]

- route: gex:pca                  # fixed values, on pbmc's donor datasets only: z-scores before the PCA
  name: pca_scaled
  datasets: ['pbmc.*']
  scale: zscore

- route: atac:lsi                 # LSI with the pipeline's parameters: run lsi

- route: atac:spectral            # on the pooled ATAC dataset, on the GPU: run spectral
  datasets: [atlas]
  spectral_n_comps: 20
  spectral_engine: gpu
```

With the example samplesheet, that makes:

| Datasets | Runs |
|---|---|
| `S1.gex`, `S2.gex`, `S3.gex`, `atlas.gex` | `pca`, `pca_grid-01` … `pca_grid-04` |
| `pbmc.D1.gex`, `pbmc.D2.gex`, … | `pca`, `pca_grid-01` … `pca_grid-04`, `pca_scaled` |
| `S1.atac`, `S2.atac` | `lsi` |
| `atlas.atac` | `lsi`, `spectral` |

| Key | Value |
|---|---|
| `route` | Required: `gex:pca`, `atac:lsi` or `atac:spectral` |
| `name` | The run name (letters, digits, `_`). Default: the route without its modality, e.g. `pca` |
| `datasets` | Glob patterns of dataset names (`atlas`, `pbmc.*`, `S?`). Default: every dataset of the route's modality |
| `normalize`, `select`, `select_on` | The steps before the embedding: a normalisation (`log1pnorm`, `tfidf` or `none`), a feature selection (`hvg`, `accessible` or `none`), and whether the selection reads the `counts` or the `normalized` values. Default: the route's (`log1pnorm` → `hvg` → `pca`; `accessible` → `tfidf` → the ATAC embedding) |
| any parameter the run's steps read | A value is fixed; a list is a grid axis. Left out, it takes the pipeline parameter |

- **A key no run of the entry reads is an error,** so typos are caught before anything runs.
- **Two entries may not make the same run name:** give them each a `name`.
- **Steps shared between runs run once.** Above, the four grid runs need one normalisation task and two
  highly-variable-gene tasks per dataset, one per `hvg_n_top_genes`.
- **`index/runs.csv`** in the output folder lists every run's parameters.

The parameters each step reads are the `stepParams()` lists in
[workflows/routes.nf](../workflows/routes.nf), and their pipeline defaults are in
`nextflow run cellgeni/nf-sc-embedding --helpFull`. More in [Runs and grids](../docs/guides/runs.md) and
[Runs sheet](../docs/reference/runs-sheet.md).

## Cell metadata

Cell annotations, such as the cell types `--label_key` (default `celltype`) names for `--scib` and the figures, can
be added to obs from a CSV, given in the samplesheet's `metadata` column. Each file has a `barcode` column, matched
to the cell names, plus any annotation columns.

[cells.csv](cells.csv) belongs to one sample:

```csv
barcode,celltype,cluster
AAACCCAAGAAACACT-1,CD4_T,0
AAACCCAAGAAACCAT-1,CD14_Mono,3
```

[cell_metadata.csv](cell_metadata.csv) covers several samples: name the same file in each of their rows. Its
`sample_id` column says which sample each row belongs to, so samples can share barcodes:

```csv
barcode,sample_id,celltype
AAACCCAAGAAACACT-1,S1,CD4_T
AAACCCAAGAAACACT-1,S2,B
```

- **Cells without a row are dropped.** Give every cell you want to keep a row.
- **Barcodes are matched to the names as they are in the input,** which `--barcode_delimiter` keeps in obs
  `original_obs_names` (`--original_names_key`) when it renames the cells.
  To match on an obs column instead of the cell names, give `--barcode_column <column>`.
- **Without a `sample_id` column,** every row of the file is matched to every sample.
- **A column obs already has** is added as `<column>_metadata`.

## REQ-85978: a real run on the Sanger farm

[req85978_samplesheet.csv](req85978_samplesheet.csv), [req85978_runs.yml](req85978_runs.yml) and
[req85978.config](req85978.config) run the pipeline on four skin-organoid multiome samples of REQ-85978, one per
sequencing batch. They are checked at the end of every development phase, on top of the synthetic test profiles.

| Datasets | From | Shows |
|---|---|---|
| `HCA_SkO15716945.gex`, `.atac`, and the 3 other samples | each sample's cellranger-arc raw `.h5` file, cut to the cells of `20251030_macs_broad.csv`, with their cell types | a 10x multiome input, shared metadata picked by `sample_id` |
| `HCA_SkO15716945.shared.gex`, `.shared.atac`, and the same for the 3 other samples | each sample's two datasets, cut to the cells both have (all of them: one `.h5` file gives both) | `--multiome_mode all`: the shared cells |
| `sko.gex` | the same 4 files, pooled | pooling with `--barcode_delimiter`, batch column `sample_id` |
| `sko.atac` | the 4 samples' cells of nfatac_screen's combined object | an AnnData input used as it is (one peak set for every sample) |
| `sko_split.<sample_id>.atac` | the same object, split by `sample_id` | `split_by` |

Every gex dataset gets `pca`, the `pca_grid` runs and `pca_regress` (depth regressed out before the PCA), every ATAC
dataset `lsi` and `spectral`, and `sko`, the only dataset with several samples, Harmony on its PCA (`pca_harmony` on
the CPU, `pca_harmony_gpu` on the GPU) and on its LSI (`lsi_harmony`), each gene scaled within each sample before the
PCA (`pca_scale_sample-01` z-scores, `-02` robust scores), the dense normalisations of the genes their Pearson
residuals select on the counts (`pca_dense-01` Pearson residuals, `-02` PFlog), and the generative models, trained on
the GPU and corrected for `sample_id`: `scvi`, `scanvi` (with the cell types, continuing `scvi`'s model) and
`peakvi`. Their models are in `sko/gex/models/` and `sko/atac/models/`.

`sko` is multiome too, but its RNA and ATAC come from different rows (`sko4` gives its ATAC), so no sample is paired
in it: `--multiome_mode all` leaves it out of the shared runs, with a warning, and the default `shared` would stop the
launch.

The ATAC object is made once, with adata-cli (about 2 minutes; 17,888 cells x 2,337,084 peaks, 6.7 GB):

```bash
adata subset /lustre/scratch127/cellgen/cellgeni/tickets/REQ-85978/results/sko/nfatac_screen/combined_anndata_object.h5ad \
    -o .dev/req85978/sko4_atac.h5ad \
    -q "sample_id in HCA_SkO15662305_HCA_SkO15716945,HCA_SkO15667378_HCA_SkO15716948,HCA_SkO15747149_HCA_SkO15747053,HCA_SkO15856736_HCA_SkO15856448"
```

Then, from the repository root (the results go to `results/REQ-85978`):

```bash
nextflow run . -profile sanger -c examples/req85978.config
```

The results, with `--multiome_mode all` ([Outputs](../docs/reference/outputs.md#folders) has every file):

```
results/REQ-85978/
  runs.csv  software_versions.yml  index/
  samples/HCA_SkO15716945/             a sample with both modalities
    HCA_SkO15716945.shared.gex.h5ad     the shared cells (all of them here), with the RNA runs
    HCA_SkO15716945.shared.atac.h5ad    the same cells' ATAC, with the ATAC runs
    embeddings/ neighbors/ lowdim/ plots/ processed/   the shared runs of both modalities
    gex/  atac/                         the runs on each modality's own cells
  samples/HCA_SkO15716948/ ...          and the 2 other samples, the same way
  sko/gex/  sko/atac/                   no sample has both modalities in sko, so no shared runs; scib/ in each
  sko_split/<sample_id>/                one modality (ATAC), so no atac/ level: sko_split.<sample_id>.atac.h5ad ...
```
