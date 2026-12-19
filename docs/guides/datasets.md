---
title: Datasets
parent: Guides
nav_order: 1
---

# Datasets: per sample, pooled, split, multiome
{: .no_toc }

A dataset is the set of cells one embedding is computed on. The samplesheet's `dataset` and `split_by` columns say
how your files become datasets, and `--multiome_mode` which cells the two modalities of a multiome dataset use.

1. TOC
{:toc}

## Choosing datasets

| Goal | Samplesheet |
|---|---|
| Each sample on its own (per-sample QC, nf-metacells without integration) | rows without `dataset`: each sample is a dataset |
| All samples together (integration, clustering, an atlas) | every row has `dataset=atlas`: one dataset of all cells |
| Both in one run | each sample listed twice: once without `dataset`, once with `dataset=atlas` |
| One object with every sample's cells | one row; add `split_by=<obs column>` for one dataset per value instead |

```
id,dataset,gex,split_by
S1,,/lustre/.../S1.h5ad,
S2,,/lustre/.../S2.h5ad,
S1,atlas,/lustre/.../S1.h5ad,
S2,atlas,/lustre/.../S2.h5ad,
pbmc,,/lustre/.../all_donors.h5ad,donor
```

This samplesheet makes `S1.gex`, `S2.gex`, `atlas.gex` and one dataset per donor of `pbmc` (`pbmc.D1.gex`,
`pbmc.D2.gex`, …). Each sample is read once, so a sample's rows must name the same files; a row may leave a
modality out, which keeps that modality of the sample out of the row's dataset.

## Pooling

Rows that share a `dataset` value are concatenated with adata-cli, in samplesheet order.

- **Features:** `--concat_join outer` (default) keeps the union of the samples' features, filling the missing ones
  with zeros; `inner` keeps the shared ones. For ATAC, call peaks once on all samples (or use one peak set) so that
  the features agree.
- **Cell names must be distinct.** 10x barcodes repeat between samples: `--barcode_delimiter _` renames every cell
  to `<barcode>_<id>` when it is read, so every dataset refers to the same names. The original names are kept in obs
  `original_obs_names` (`--original_names_key`).
- **The batch column** `--batch_key` (default `sample`) is added with the samplesheet ids, unless every pooled
  object already has that column; then theirs is kept. A mix of objects with and without it fails. Batches drive
  the scib scores and the default plot colours; a dataset with one batch gets no scores.
- **A pooled embedding is one object.** It is computed on all the cells together, and is never cut back into
  samples.

## Splitting

`split_by` names an obs column of a one-row dataset: the object is cut into one dataset per value, named
`<dataset>.<value>`, and each part is embedded on its own. The values become part of dataset names, so they should
not contain a `.`, and `shared`, `gex` and `atac` are refused (their folders would meet a multiome dataset's). A
runs-sheet entry that should run on the parts matches them with a pattern: `datasets: ['pbmc.*']`.

## Multiome datasets

A dataset (or a sample) is multiome when its rows give both modalities. `--multiome_mode` says which cells its runs
use:

| `--multiome_mode` | Runs | Folders of `atlas` |
|---|---|---|
| `shared` (default) | each modality on the cells both modalities have | `atlas/` |
| `independent` | each modality on all of its own cells | `atlas/gex/`, `atlas/atac/` |
| `all` | both | `atlas/`, `atlas/gex/`, `atlas/atac/` |

- **The shared cells** are the cell names the dataset's gex and atac objects have in common, in the gex object's
  order. They make two datasets, `atlas.shared.gex` and `atlas.shared.atac`, with the same cells in the same order,
  so their runs sit together in one folder: one listing, one figure per colour with a panel per run of either
  modality, and one scib table, where each run is scored against its own modality's baseline.
- **A sample is paired in a dataset** when the dataset's rows give its gex and its atac. Under `shared`, a multiome
  dataset with a sample that is not paired stops the launch. Under `all`, such a sample is left out of the shared
  cells, with a warning, and stays in the runs on each modality's own cells. A sample's cells are in the shared
  cells only if both objects have them under the same names, so give both modalities the same barcodes (a Cell
  Ranger ARC `.h5` file does).
- **A dataset or sample with one modality** runs on its own cells, in its own folder, whatever the mode.
- **Runs:** each run applies to the shared cells as to any other dataset of its modality, by the dataset's name
  (`datasets: [atlas]` matches `atlas.shared.atac` too). A multiome dataset with shared cells needs runs of both
  modalities, or the launch stops. The runs sheet's multiome routes embed the two modalities together, on the shared
  cells only ([Modality integration](../methods/multiome/index.md)).
- **Labels:** each shared object keeps its own obs. scib compares the runs of a folder on the same labelled cells,
  so both objects must label the same cells: give the labels through the samplesheet's `metadata` column, which
  serves both modalities of a row, or the same column in both objects.

For the samplesheet above with an ATAC file for S1 and S2 but not S3, and `--multiome_mode all`, `atlas` gets shared
cells from S1 and S2, with a warning about S3, and `atlas/gex/` holds all three samples' RNA.

## Cell metadata

The `metadata` column takes a CSV of cell annotations, matched to the cell names by its `barcode` column:

```
barcode,sample_id,celltype
AAACCCAAGAAACACT-1,S1,CD4_T
AAACCCAAGAAACACT-1,S2,B
```

- **A `sample_id` column** lets one file serve several samples: name it in each sample's row.
- **Cells without a row are dropped.**
- **Barcodes match the names in the input,** before `--barcode_delimiter` renames them. To match an obs column
  instead, give `--barcode_column <column>`.
- **A column obs already has** is added as `<column>_metadata`.

The columns `--label_key` (default `celltype`) and `--batch_key` name serve the figures and scib.

## Inputs

| Input | Read as |
|---|---|
| `.h5ad`, `.zarr` | as it is; counts from `X`, or `--gex_counts_key`/`--atac_counts_key` (`layers/<name>`, `raw/X`) |
| 10x `.h5` | converted with adata-cli; a Cell Ranger ARC file gives its gene counts to `gex` and its peak counts to `atac` |
| 10x mtx folder | converted (`matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz`) |

RNA features are named by gene id, with the symbols in `var['gene_symbols']`; figures take either. RNA counts must
be whole numbers: log-normalised values given as counts are refused.

## Output folders

Every dataset gets a folder in `--outdir`:

- the dataset's name, and a folder per value for a split dataset (`pbmc/D1/`);
- the samples go under `samples/` when any row names a dataset, so they never mix with the named datasets;
- a multiome dataset has its shared cells in that folder, and its runs on each modality's own cells in `gex/` and
  `atac/` inside it ([above](#multiome-datasets)).

`samples` and `index` are the names of output folders, and `shared` names the shared cells, so no dataset or sample
may have them.
