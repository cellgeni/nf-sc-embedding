---
title: Samplesheet
parent: Reference
nav_order: 2
---

# Samplesheet
{: .no_toc }

`--input`: one row per input object and dataset, as CSV, TSV, YAML or JSON. The schema is
[`assets/schema_input.json`](https://github.com/cellgeni/nf-sc-embedding/blob/main/assets/schema_input.json);
[Datasets](../guides/datasets.md) shows how rows make datasets.

1. TOC
{:toc}

## Columns

| Column | Required | Value |
|---|---|---|
| `id` | yes | The sample's name: letters, digits, `_` or `-` |
| `dataset` | no | Rows that share it are pooled into one dataset. Empty: the sample is a dataset of its own, named by its `id`. Letters, digits, `_` or `-` |
| `gex` | `gex` or `atac` | The RNA counts: an `.h5ad` file, a `.zarr` store, a 10x `.h5` file or a 10x mtx folder |
| `atac` | `gex` or `atac` | The ATAC counts, in the same formats |
| `metadata` | no | A CSV of cell annotations to add to obs ([below](#cell-metadata)) |
| `split_by` | no | An obs column: the object is cut into one dataset per value of that column |

A dataset is named `<dataset>.<modality>` (`atlas.gex`), a part of a split one `<dataset>.<value>.<modality>`
(`pbmc.D1.gex`), and the shared cells of a multiome one `<dataset>.shared.<modality>` (`atlas.shared.gex`).

A row can leave a modality out, which keeps that modality of the sample out of the row's dataset.

## Checks

At launch, before any task runs, the pipeline lists every problem it finds and stops:

- a value that does not fit its column, or a path that does not exist or has spaces (relative paths are read from
  the folder Nextflow is launched in);
- an `id` twice in one dataset;
- a sample whose rows name different files: each sample is read once, however many datasets it is in;
- `split_by` on a dataset of more than one row;
- a sample or dataset named `samples` or `index`, which are output folders, or `shared`, which names a multiome
  dataset's shared cells;
- under `--multiome_mode shared` (the default), a multiome dataset with a sample that does not give both modalities
  in it ([Datasets](../guides/datasets.md#multiome-datasets));
- a runs sheet that does not agree: a modality without a route, a route without data, or a `datasets` pattern that
  matches nothing ([Runs sheet](runs-sheet.md#checks)).

Some things show only once the data is read:

- **Pooled samples need distinct cell names:** pooling objects that share cell names fails. If samples share
  barcodes, give `--barcode_delimiter _` to rename the cells `<barcode>_<id>`.
- **`split_by` values become part of dataset names,** so they should not contain a `.`, and `shared`, `gex` and
  `atac` stop the run.
- **RNA counts must be whole numbers:** normalised values given as counts are refused.

## Input formats

| Input | Read as |
|---|---|
| `.h5ad`, `.zarr` | as it is: counts from `X`, or from `--gex_counts_key` / `--atac_counts_key` (`layers/<name>`, `raw/X`) |
| 10x `.h5` | converted with adata-cli. A Cell Ranger ARC file gives its gene counts to `gex` and its peak counts to `atac`, so name it in both columns |
| 10x mtx folder | converted with adata-cli: `matrix.mtx.gz`, `barcodes.tsv.gz` and `features.tsv.gz` |

A converted 10x input names its RNA features by gene id, with the symbols in `var['gene_symbols']`.

## Cell metadata

A `metadata` CSV adds cell annotations to obs, such as the labels `--label_key` names. Its `barcode` column is
matched to the cell names; every other column is added.

For one sample:

```csv
barcode,celltype,cluster
AAACCCAAGAAACACT-1,CD4_T,0
AAACCCAAGAAACCAT-1,CD14_Mono,3
```

For several samples, named in each of their rows, with a `sample_id` column saying which sample each row belongs to
(so samples can share barcodes):

```csv
barcode,sample_id,celltype
AAACCCAAGAAACACT-1,S1,CD4_T
AAACCCAAGAAACACT-1,S2,B
```

- **Cells without a row are dropped.**
- **Without a `sample_id` column,** every row is matched to every sample that names the file.
- **Barcodes match the names in the input,** before `--barcode_delimiter` renames them (the original names stay in
  obs `--original_names_key`). To match an obs column instead, give `--barcode_column <column>`.
- **A column obs already has** is added as `<column>_metadata`.

## Example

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

| Rows | Input | Datasets |
|---|---|---|
| `S1` | a multiome sample as two `.h5ad` files, with a cell-metadata CSV | `S1.gex`, `S1.atac` |
| `S2` | a multiome sample as one Cell Ranger ARC `.h5` file, named in both columns | `S2.gex`, `S2.atac` |
| `S3` | an RNA sample as a 10x mtx folder | `S3.gex` |
| `S1`, `S2`, `S3` with `dataset` `atlas` | the same samples again, pooled | `atlas.gex` (S1, S2, S3), `atlas.atac` (S1, S2) |
| `S1`, `S2`, and `atlas`'s S1 and S2, with `--multiome_mode all` | the cells both modalities share | `S1.shared.gex`, `S1.shared.atac`, the same for `S2`, and `atlas.shared.gex`, `atlas.shared.atac` (S1, S2) |
| `pbmc` | one object with every donor's cells | one dataset per value of obs `donor`: `pbmc.D1.gex`, `pbmc.D2.gex`, … |

Under the default `--multiome_mode shared`, this samplesheet stops at launch: `atlas` is multiome, but S3 gives it
RNA only. `--multiome_mode all` leaves S3 out of `atlas`'s shared cells, with a warning
([Datasets](../guides/datasets.md#multiome-datasets)).

The repository's [`examples/`](https://github.com/cellgeni/nf-sc-embedding/tree/main/examples) folder has this
samplesheet and the metadata files it names.
