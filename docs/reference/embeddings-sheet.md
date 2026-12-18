---
title: Embeddings sheet
parent: Reference
nav_order: 4
---

# Embeddings sheet
{: .no_toc }

`--embeddings`, in place of `--input` and `--runs`: one row per existing embedding, as CSV, TSV, YAML or JSON. The
schema is
[`assets/schema_embeddings.json`](https://github.com/cellgeni/nf-sc-embedding/blob/main/assets/schema_embeddings.json);
[Starting from embeddings](../guides/from-embeddings.md) shows how to use it.

1. TOC
{:toc}

## Columns

| Column | Required | Value |
|---|---|---|
| `dataset` | yes | `<name>.<modality>`, e.g. `atlas.gex`, `pbmc.D1.gex` for a part of a split dataset, or `atlas.shared.gex` for a multiome dataset's shared cells. Names of letters, digits, `_` or `-`, joined by `.` |
| `modality` | yes | `gex` or `atac`, the end of `dataset` |
| `run` | yes | The embedding's name in the outputs: letters, digits, `_` or `-` |
| `key` | yes | Its obsm entry in `embeddings` |
| `embeddings` | yes | An `.h5ad` file or `.zarr` store holding that entry. Only its cell names and that entry are read |
| `adata` | yes | The dataset's counts object (`.h5ad` or `.zarr`), with the obs columns `--batch_key` and `--label_key` name |
| `route` | no | How the embedding was made, copied to the outputs' `route` column. Default `external` |
| `dir` | no | The dataset's folder under `--outdir`, such as `atlas/gex`: names of letters, digits, `_` or `-`, joined by `/`. Default: the dataset's name with each `.` a level (`pbmc.D1` → `pbmc/D1`), then `/gex` or `/atac` when the sheet has both modalities for that name; `atlas.shared.gex` and `atlas.shared.atac` share `atlas` |
| `params` | no | The run's parameters, as `key=value` pairs joined by `;`, e.g. `pca_n_comps=30;seed=4` or `n_latent=10`. The listings show them as a full run's: one column per parameter. Default: none |

Other columns are ignored, so a previous run's `index/embeddings.csv` is an embeddings sheet as it is: its `route`,
`dir` and `params` are kept, and the outputs land in the same folders with the same parameters.

```csv
dataset,modality,run,key,embeddings,adata
atlas.gex,gex,scvi,X_scVI,/data/atlas_scvi.h5ad,/data/atlas.h5ad
atlas.gex,gex,harmony,X_pca_harmony,/data/atlas.h5ad,/data/atlas.h5ad
atlas.atac,atac,peakvi,X_peakvi,/data/atlas_atac.h5ad,/data/atlas_atac.h5ad
```

## Checks

At launch, before any task runs, the pipeline lists every problem it finds and stops:

- a value that does not fit its column, or a path that does not exist;
- a `dataset` that does not end with `.<modality>`;
- a dataset whose rows name different counts objects or different folders;
- two datasets with the same folder, unless they are the two modalities of one dataset's shared cells
  (`atlas.shared.gex` and `atlas.shared.atac`), or a folder that is `index` or inside it;
- two embeddings of one dataset with the same `run`, or a run named `pca_baseline` or `lsi_baseline`.

When the embeddings are read, each must hold exactly the cells of its counts object, matched by name in any order.
An embedding that lacks some of them, or has cells the counts object lacks, stops the run with the run's name and
the number of cells.

## What the outputs say

- **Counts objects are not copied:** `index/datasets.csv` and `index/embeddings.csv` name them where the sheet
  points. A shared folder has no slim object, so each of its two datasets gets its object again, with the counts
  and the sheet's embeddings and UMAPs, and the index files name that one.
- **`runs.csv`** lists each run name with its route, the datasets whose rows have it and their `params`, and no
  steps; a name whose rows give different parameters has a row for each. `index/datasets.csv` lists no samples.
- **`embeddings/embeddings.csv`** gives each row's route (default `external`), its run name as task and its
  `params` as parameter columns, with no device or runtime: the pipeline did not compute the embeddings.

[Outputs](outputs.md#starting-from-embeddings) has the rest.
