---
title: Datasets
parent: Guides
nav_order: 1
---

# Datasets: per sample, pooled, split
{: .no_toc }

A dataset is the set of cells one embedding is computed on. The samplesheet's `dataset` and `split_by` columns say
how your files become datasets.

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
not contain a `.`. A runs-sheet entry that should run on the parts matches them with a pattern: `datasets:
['pbmc.*']`.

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

- `gex/` or `atac/` first, when the samplesheet has both modalities;
- then the dataset's name, and a folder per value for a split dataset (`pbmc/D1/`);
- the samples go under `samples/` when any row names a dataset, so they never mix with the named datasets.

`samples` and `index` are the names of output folders, so no dataset or sample may have them.
