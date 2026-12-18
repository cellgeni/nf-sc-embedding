---
title: Data flow
parent: Developers
nav_order: 2
---

# Data flow
{: .no_toc }

How the channels change inside each workflow, on one running example. Every workflow's comments give:

- the type of every channel it takes, makes and emits, its count on the running example and one example id;
- what each operator does;
- the input and output record of each process it calls.

1. TOC
{:toc}

## Workflows

| Workflow | File | What it does |
|---|---|---|
| main | [`main.nf`](https://github.com/cellgeni/nf-sc-embedding/blob/main/main.nf) | Reads and checks the sheets, plans the runs, makes each dataset's runs, publishes the results |
| INGEST | [`subworkflows/local/ingest`](https://github.com/cellgeni/nf-sc-embedding/blob/main/subworkflows/local/ingest/main.nf) | One AnnData per sample and modality: 10x inputs converted, cells renamed, metadata attached |
| DATASETS | [`subworkflows/local/datasets`](https://github.com/cellgeni/nf-sc-embedding/blob/main/subworkflows/local/datasets/main.nf) | Single samples, pooled samples and split objects, each inspected |
| FROM_EMBEDDINGS | [`subworkflows/local/from_embeddings`](https://github.com/cellgeni/nf-sc-embedding/blob/main/subworkflows/local/from_embeddings/main.nf) | With `--embeddings`, in place of the three above and the embedding steps: the same Dataset and Embedding records, from the sheet |
| EMBED_GEX | [`subworkflows/local/embed_gex`](https://github.com/cellgeni/nf-sc-embedding/blob/main/subworkflows/local/embed_gex/main.nf) | `gex:pca`: one embedding per run, tasks shared between runs |
| EMBED_ATAC | [`subworkflows/local/embed_atac`](https://github.com/cellgeni/nf-sc-embedding/blob/main/subworkflows/local/embed_atac/main.nf) | `atac:lsi` and `atac:spectral`, the same way |
| NEIGHBORS | [`subworkflows/local/neighbors`](https://github.com/cellgeni/nf-sc-embedding/blob/main/subworkflows/local/neighbors/main.nf) | An exact kNN graph per embedding task, back on each run |
| VISUALISE | [`subworkflows/local/visualise`](https://github.com/cellgeni/nf-sc-embedding/blob/main/subworkflows/local/visualise/main.nf) | A UMAP per embedding task, drawn from its graph, and the figures of each dataset |
| EVALUATE | [`subworkflows/local/evaluate`](https://github.com/cellgeni/nf-sc-embedding/blob/main/subworkflows/local/evaluate/main.nf) | scib-metrics per embedding task, one table per dataset |
| ASSEMBLE | [`subworkflows/local/assemble`](https://github.com/cellgeni/nf-sc-embedding/blob/main/subworkflows/local/assemble/main.nf) | Each dataset's slim object, its listings (embeddings, neighbors, umap), numpy and npz files; with `--assemble`, its counts object with every embedding |

## Running example

[`examples/samplesheet.csv`](https://github.com/cellgeni/nf-sc-embedding/blob/main/examples/samplesheet.csv) with
[`examples/runs.yml`](https://github.com/cellgeni/nf-sc-embedding/blob/main/examples/runs.yml) and `--scib`. The
pbmc object is taken to hold two donors, D1 and D2.

| Dataset | Samples | Made by | Batches | Runs |
|---|---|---|---|---|
| `S1.gex`, `S1.atac` | S1 | S1's objects, with its `cells.csv` attached | 1 | 5; 1 (`lsi`) |
| `S2.gex`, `S2.atac` | S2 | converted from the Cell Ranger ARC `.h5` | 1 | 5; 1 (`lsi`) |
| `S3.gex` | S3 | converted from the mtx folder | 1 | 5 |
| `atlas.gex` | S1, S2, S3 | concatenated | 3 | 5, and `pca_baseline` |
| `atlas.atac` | S1, S2 | concatenated (S3 has no ATAC file) | 2 | 2 (`lsi`, `spectral`), and `lsi_baseline` |
| `pbmc.D1.gex`, `pbmc.D2.gex` | pbmc | pbmc's object cut by obs `donor` | 1 | 6 each (with `pca_scaled`) |

7 rows make 11 members (a row and a modality it names), 6 assays (a sample and modality), 9 datasets and 36 runs.
scib scores only `atlas.gex` and `atlas.atac`, so only they get a baseline: 38 Run records in all.

The RNA runs on `atlas.gex`, and the tasks they share:

| Run | `hvg_n_top_genes` | `pca_n_comps` | Normalisation task | HVG task | PCA task |
|---|---|---|---|---|---|
| `pca` | 5000 | 50 | `log1pnorm` | `hvg-01` | `pca-01` |
| `pca_grid-01` | 2000 | 30 | `log1pnorm` | `hvg-02` | `pca-02` |
| `pca_grid-02` | 2000 | 50 | `log1pnorm` | `hvg-02` | `pca-03` |
| `pca_grid-03` | 5000 | 30 | `log1pnorm` | `hvg-01` | `pca-04` |
| `pca_grid-04` | 5000 | 50 | `log1pnorm` | `hvg-01` | `pca-01` |
| `pca_baseline` | 5000 | 50 | `log1pnorm` | `hvg-01` | `pca-01` |

Every run takes the route's default steps, `log1pnorm` → `hvg` → `pca`. `pca_scaled` (on the pbmc parts only) is
`pca-05`, after the same `log1pnorm` and `hvg-01`. On `atlas.atac`, `lsi` and `lsi_baseline` run the tasks
`accessible`, `tfidf` and `lsi`, and `spectral` the same `accessible` and `tfidf` and then `spectral`. A task name is
numbered only when its step has more than one distinct signature among the runs; a signature is the step's
parameters and the steps before it, in order, with theirs.

## Ids

| Item | Id | Example |
|---|---|---|
| sample | `<id>` | `S1` |
| assay | `<sample>.<modality>` | `S1.gex` |
| dataset | `<name>.<modality>` | `atlas.gex`, `pbmc.D1.gex` |
| run | `<dataset>.<run>` | `atlas.gex.pca_grid-01` |
| task | `<dataset>.<task name>` | `atlas.gex.pca-02` |
| graph task | `<embedding task>.neighbors` | `atlas.gex.pca-02.neighbors` |
| UMAP task | `<embedding task>.umap` | `atlas.gex.pca-02.umap` |

Names never contain a `.`, so ids split unambiguously.

## Glossary

The plan (`specs`) is worked out in `main.nf` before any task starts; everything else is a channel item.

| Term | What it is | Example | Code |
|---|---|---|---|
| sample | One samplesheet `id`. Rows that repeat it name the same files (`checkRows`). | `S1` | `Row` |
| member | One row and one modality it names, with its dataset and folder. | `atlas.gex`'s `S1.gex` | `membersOf`, `Member` |
| assay | One modality of one sample, ingested once: converted from 10x, renamed, metadata attached, or the input as it is. | `S1.gex` | INGEST, `Assay` |
| dataset | The cells one set of embeddings is computed on: one assay as it is, several concatenated, or one part of a split. | `atlas.gex`, `pbmc.D1.gex` | DATASETS, `Dataset` |
| route | An embedding for one modality, with default steps before it. | `gex:pca` | `routeEmbedding`, `routeDefaults` |
| chain | A run's steps: a selection and a normalisation (`normalize`, `select`, `select_on`), in either order, then the route's embedding. | `log1pnorm` → `hvg` → `pca` | `chainPoints`, `runSteps` |
| step | One process in a chain. It declares the parameters it reads. | `log1pnorm`, `hvg`, `pca`, `tfidf`, `accessible`, `lsi` | `modalitySteps`, `stepParams` |
| entry | One runs-sheet item. A list value is a grid axis, not yet expanded. | `route: gex:pca, name: pca_grid, hvg_n_top_genes: [2000, 5000]` | `runSpecs` |
| spec | One grid point of an entry: its name, route, resolved parameters, dataset patterns and each step's task name. Not tied to a dataset yet. | `pca_grid-01` | `gridPoints`, `RunSpec` |
| run | One spec on one dataset, carrying what later steps need: the counts object, `nnz`, the batch count, the folder and the dataset's run count. | `atlas.gex.pca_grid-01` | `main.nf` STEP 4, `Run` |
| task name | `<step>[-NN]`. Specs that agree on a step's parameters, and on those of every step before it, get the same name. | `pca-02` | `nameTasks` |
| task | One process call: one step on one dataset. Every run whose spec has that task name uses it. | `atlas.gex.pca-02` | EMBED_* |
| embedding | A run's result: a slim `.h5ad` with the cell names and one obsm entry, from the run's last task. Runs that share the task share the file. | `atlas.gex.pca-01.pca.h5ad` | `Embedding` |
| `n_runs` | How many runs a dataset has. Steps that gather a dataset's runs (`groupBy`) start as soon as that many have arrived. | 5 for `atlas.gex` | `Run`, `Embedding`, `Neighbors`, `Umap` |
| baseline | scib's unintegrated reference for PCR comparison, one per modality, on datasets with two or more batches. Not a run: no figures, no table row. | `pca_baseline`, `lsi_baseline` | `baselineRuns`, `baselineSpecs` |
| engine | `cpu` or `gpu`, resolved per step. Part of a step's parameters, so a CPU and a GPU run never share a task. | `gpu` | `resolveEngine`, `meta.engine` |
| graph | A run's kNN graph: a slim `.h5ad` with the cell names and obsp connectivities and distances, from its embedding task. Published as two npz files. | `atlas.gex.pca-01.neighbors.neighbors.h5ad` | NEIGHBORS, `Neighbors` |
| slim object | One per dataset: its obs and every run's embedding and UMAP in obsm, no counts or graphs. | `atlas.gex.embeddings.h5ad` | ASSEMBLE, `Master` |
| listing | One per dataset and kind of entry (embeddings, neighbors, umap): a CSV and a JSON, a row per run with its route or embedding, task, parameters and step summaries. | `embeddings/embeddings.csv` | ASSEMBLE, `Master` |
| folder | A dataset's output folder, relative to `--outdir`, set once by `membersOf` and carried by every record after it. | `gex/atlas`, `gex/samples/S1` | `dir` |

## One sample, from its rows to its files

Sample `S1`, followed on its RNA side. Its ATAC side goes the same way into `S1.atac` and `atlas.atac`.

| Workflow | Operator or process | Gives | Id | File |
|---|---|---|---|---|
| samplesheet | rows 1 and 4 | two rows: dataset empty, and dataset `atlas` | `S1` | `/data/S1/gex.h5ad`, `atac.h5ad`, `cells.csv` |
| main.nf | `checkRows`, `membersOf` | four members, one per row and modality | `S1.gex`, `S1.atac`, and `atlas.gex`'s and `atlas.atac`'s | folders `gex/samples/S1`, `atac/samples/S1`, `gex/atlas`, `atac/atlas` |
| INGEST | ADATA_ATTACHOBS (`cells.csv`) | one Assay per modality, once | `S1.gex`, `S1.atac` | `S1.gex.h5ad` |
| DATASETS | the assay as it is, then ANNDATA_INSPECT | the dataset of S1 alone | `S1.gex` | `S1.gex.h5ad`, `S1.gex.inspect.json` |
| DATASETS | ADATA_CONCAT with `S2.gex` and `S3.gex`, then ANNDATA_INSPECT | the pooled dataset | `atlas.gex` | `atlas.gex.h5ad` |
| main.nf | STEP 4 | 5 runs | `S1.gex.pca`, `S1.gex.pca_grid-01` … `-04` | |
| EMBED_GEX | SCANPY_LOG1PNORM | 1 task: every gene | `S1.gex.log1pnorm` | `S1.gex.log1pnorm.log1pnorm.h5ad` |
| EMBED_GEX | SCANPY_HVG_AFTER | 2 tasks: the selected genes of the normalised object | `S1.gex.hvg-01`, `-02` | `S1.gex.hvg-01.hvg.h5ad` |
| EMBED_GEX | SCANPY_PCA | 4 tasks, each on its HVG task's matrix | `S1.gex.pca-01` … `-04` | `S1.gex.pca-01.pca.h5ad` |
| EMBED_GEX | join back to the runs | 5 embeddings; `pca` and `pca_grid-04` both point at `pca-01`'s file | `S1.gex.pca`, … | `S1.gex.pca-01.pca.h5ad` |
| NEIGHBORS | SCANPY_NEIGHBORS | 4 graph tasks, fanned back out to 5 runs | `S1.gex.pca-01.neighbors` | `S1.gex.pca-01.neighbors.neighbors.h5ad` |
| VISUALISE | SCANPY_UMAP | 4 UMAP tasks, each from its embedding and graph, fanned back out to 5 runs | `S1.gex.pca-01.umap` | `S1.gex.pca-01.umap.umap.h5ad` |
| VISUALISE | SCANPY_PLOTEMBEDDING | the dataset's figures, coloured by `celltype` only (one batch) | `S1.gex` | `celltype.png`, `celltype/pca.png` … `celltype/pca_grid-04.png` (6) |
| EVALUATE | none | no scores: `S1.gex` has one batch | | |
| ASSEMBLE | ANNDATA_ASSEMBLE_EMBEDDINGS | the slim object, its three listings, the numpy and npz files | `S1.gex` | `S1.gex.embeddings.h5ad`, `pca.npy`, `pca.connectivities.npz`, … |
| ASSEMBLE | STEP 5 | the 2 matrices the PCAs read, and their listing | `S1.gex.hvg-01`, `-02` | `processed/hvg-01.h5ad`, `processed/processed.csv` |

Published under `results/gex/samples/S1/`:

```
S1.gex.h5ad, S1.gex.inspect.json            the dataset
S1.gex.embeddings.h5ad                      obs, and X_<run> and X_umap_<run> for the 5 runs
embeddings/embeddings.csv, embeddings.json, obs_names.txt
neighbors/neighbors.csv, neighbors.json, umap/umap.csv, umap.json
embeddings/<run>.npy, umap/<run>.npy        5 runs each (pca and pca_grid-04 hold the same values)
processed/hvg-01.h5ad, hvg-02.h5ad, processed.csv   the log-normalised genes the PCAs read
neighbors/<run>.connectivities.npz, <run>.distances.npz
plots/celltype.png, celltype/<run>.png
```

and one row in `index/datasets.csv`, five in `index/embeddings.csv` and two in `index/processed.csv`. `runs.csv`, at
the top, lists specs, not runs, so its rows name no dataset. S1's cells also appear in `results/gex/atlas/`, the only
one of its RNA datasets with a `scib/` folder.
