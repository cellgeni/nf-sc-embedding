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
| SHARED | [`subworkflows/local/shared`](https://github.com/cellgeni/nf-sc-embedding/blob/main/subworkflows/local/shared/main.nf) | With `--multiome_mode shared` or `all`: each multiome dataset's gex and atac cut to the cells they share, in one order, as two datasets of one folder |
| FROM_EMBEDDINGS | [`subworkflows/local/from_embeddings`](https://github.com/cellgeni/nf-sc-embedding/blob/main/subworkflows/local/from_embeddings/main.nf) | With `--embeddings`, in place of the three above and the embedding steps: the same Dataset and Embedding records, from the sheet |
| EMBED_GEX | [`subworkflows/local/embed_gex`](https://github.com/cellgeni/nf-sc-embedding/blob/main/subworkflows/local/embed_gex/main.nf) | `gex:pca`, `gex:scvi`, `gex:scanvi`, `gex:resolvi`, `gex:scviva` and `gex:banksy`: one embedding per run, tasks shared between runs, and the trained models |
| EMBED_ATAC | [`subworkflows/local/embed_atac`](https://github.com/cellgeni/nf-sc-embedding/blob/main/subworkflows/local/embed_atac/main.nf) | `atac:lsi`, `atac:spectral` and `atac:peakvi`, the same way |
| EMBED_MULTIOME | [`subworkflows/local/embed_multiome`](https://github.com/cellgeni/nf-sc-embedding/blob/main/subworkflows/local/embed_multiome/main.nf) | `multiome:wnn`, `multiome:mofa`, `multiome:spectral` and `multiome:multivi`: one task per distinct pair of input runs and parameters, from the gex and atac runs' embeddings (after INTEGRATE) |
| NEIGHBORS | [`subworkflows/local/neighbors`](https://github.com/cellgeni/nf-sc-embedding/blob/main/subworkflows/local/neighbors/main.nf) | An exact kNN graph per embedding task, back on each run |
| VISUALISE | [`subworkflows/local/visualise`](https://github.com/cellgeni/nf-sc-embedding/blob/main/subworkflows/local/visualise/main.nf) | A UMAP (drawn from its graph) and a t-SNE per embedding task, as `--lowdim` asks, and the figures of each folder |
| EVALUATE | [`subworkflows/local/evaluate`](https://github.com/cellgeni/nf-sc-embedding/blob/main/subworkflows/local/evaluate/main.nf) | scib-metrics per embedding task, one table per folder |
| ASSEMBLE | [`subworkflows/local/assemble`](https://github.com/cellgeni/nf-sc-embedding/blob/main/subworkflows/local/assemble/main.nf) | Each folder's slim object, its listings (embeddings, neighbors, umap, tsne), numpy and npz files; a shared folder's two objects; with `--assemble`, each other counts object with every embedding |

## Running example

[`examples/samplesheet.csv`](https://github.com/cellgeni/nf-sc-embedding/blob/main/examples/samplesheet.csv) with
[`examples/runs.yml`](https://github.com/cellgeni/nf-sc-embedding/blob/main/examples/runs.yml), `--multiome_mode all`
and `--scib`. The pbmc object is taken to hold two donors, D1 and D2. S1, S2 and atlas are multiome, so each gets
runs on its own cells per modality and runs on the cells both modalities share; atlas's S3 has no ATAC file, so it
is left out of atlas's shared cells (a warning at launch).

| Dataset | Samples | Made by | Batches | Folder | Runs |
|---|---|---|---|---|---|
| `S1.gex`, `S1.atac` | S1 | S1's objects, with its `cells.csv` attached | 1 | `samples/S1/gex`, `samples/S1/atac` | 5; 1 (`lsi`) |
| `S2.gex`, `S2.atac` | S2 | converted from the Cell Ranger ARC `.h5` | 1 | `samples/S2/gex`, `samples/S2/atac` | 5; 1 (`lsi`) |
| `S3.gex` | S3 | converted from the mtx folder | 1 | `samples/S3` | 5 |
| `atlas.gex` | S1, S2, S3 | concatenated | 3 | `atlas/gex` | 5, and `pca_baseline` |
| `atlas.atac` | S1, S2 | concatenated (S3 has no ATAC file) | 2 | `atlas/atac` | 2 (`lsi`, `spectral`), and `lsi_baseline` |
| `pbmc.D1.gex`, `pbmc.D2.gex` | pbmc | pbmc's object cut by obs `donor` | 1 | `pbmc/D1`, `pbmc/D2` | 6 each (with `pca_scaled`) |
| `S1.shared.gex`, `S1.shared.atac` | S1 | `S1.gex` and `S1.atac` cut to the cells they share | 1 | `samples/S1` | 5; 1 (`lsi`) |
| `S2.shared.gex`, `S2.shared.atac` | S2 | the same | 1 | `samples/S2` | 5; 1 (`lsi`) |
| `atlas.shared.gex`, `atlas.shared.atac` | S1, S2 | `atlas.gex` and `atlas.atac` cut to the cells they share | 2 | `atlas` | 5, and `pca_baseline`; 2, and `lsi_baseline` |

7 rows make 11 members (a row and a modality it names), 6 assays (a sample and modality), 9 datasets on their own
cells, 6 on shared cells and 55 runs (47 RNA, 8 ATAC). scib scores the datasets with two or more batches, `atlas.gex`,
`atlas.atac` and atlas's shared cells, so only they get a baseline: 59 Run records in all. The 15 datasets fill 12
folders: each dataset on its own cells has one, and each pair of shared datasets shares one.

The RNA runs on `atlas.gex`, and the tasks they share:

| Run | `hvg_n_top_genes` | `pca_n_comps` | Normalisation task | HVG task | PCA task |
|---|---|---|---|---|---|
| `pca` | 5000 | 50 | `log1pnorm` | `hvg-01` | `pca-01` |
| `pca_grid-01` | 2000 | 30 | `log1pnorm` | `hvg-02` | `pca-02` |
| `pca_grid-02` | 2000 | 50 | `log1pnorm` | `hvg-02` | `pca-03` |
| `pca_grid-03` | 5000 | 30 | `log1pnorm` | `hvg-01` | `pca-04` |
| `pca_grid-04` | 5000 | 50 | `log1pnorm` | `hvg-01` | `pca-01` |
| `pca_baseline` | 5000 | 50 | `log1pnorm` | `hvg-01` | `pca-01` |

Every run takes the route's default steps, `log1pnorm` → `hvg` → `pca`. `pca_scaled` (on the pbmc parts only) adds
a scaling step (`scale: zscore`): `log1pnorm` → `hvg-01` → `scale` → `pca-05`. On `atlas.atac`, `lsi` and `lsi_baseline` run the tasks
`accessible`, `tfidf` and `lsi`, and `spectral` the same `accessible` and `tfidf` and then `spectral`. A task name is
numbered only when its step has more than one distinct signature among the runs; a signature is the step's
parameters and the steps before it, in order, with theirs.

## Ids

| Item | Id | Example |
|---|---|---|
| sample | `<id>` | `S1` |
| assay | `<sample>.<modality>` | `S1.gex` |
| dataset | `<name>.<modality>` | `atlas.gex`, `pbmc.D1.gex` |
| shared dataset | `<name>.shared.<modality>` | `atlas.shared.gex` |
| unit (folder) | the dataset, or `<name>.shared` for a shared folder | `atlas.gex`, `atlas.shared` |
| run | `<dataset>.<run>` | `atlas.gex.pca_grid-01` |
| task | `<dataset>.<task name>` | `atlas.gex.pca-02`, `atlas.shared.atac.tfidf` |
| graph task | `<embedding task>.neighbors` | `atlas.gex.pca-02.neighbors` |
| UMAP or t-SNE task | `<embedding task>.umap`, `.tsne` | `atlas.gex.pca-02.umap` |

Names never contain a `.`, so ids split unambiguously.

## Glossary

The plan (`specs`) is worked out in `main.nf` before any task starts; everything else is a channel item.

| Term | What it is | Example | Code |
|---|---|---|---|
| sample | One samplesheet `id`. Rows that repeat it name the same files (`checkRows`). | `S1` | `Row` |
| member | One row and one modality it names, with its dataset and folder. | `atlas.gex`'s `S1.gex` | `membersOf`, `Member` |
| assay | One modality of one sample, ingested once: converted from 10x, renamed, metadata attached, or the input as it is. | `S1.gex` | INGEST, `Assay` |
| dataset | The cells one set of embeddings is computed on: one assay as it is, several concatenated, or one part of a split. | `atlas.gex`, `pbmc.D1.gex` | DATASETS, `Dataset` |
| shared cells | A multiome dataset's gex and atac cut to the cell names they share, in the gex object's order: two datasets with the same cells. | `atlas.shared.gex`, `atlas.shared.atac` | SHARED, ANNDATA_INTERSECT |
| unit | What one folder gathers: a dataset, or the two datasets of shared cells, whose runs share a listing, a figure set and a scib table. | `atlas.gex`, `atlas.shared` | `unit` |
| route | An embedding for one modality, with default steps before it. | `gex:pca` | `routeEmbedding`, `routeDefaults` |
| chain | A run's steps: a selection and a normalisation (`normalize`, `select`, `select_on`), in either order, then the route's embedding. | `log1pnorm` → `hvg` → `pca` | `chainPoints`, `runSteps` |
| step | One process in a chain. It declares the parameters it reads. | `log1pnorm`, `hvg`, `pca`, `tfidf`, `accessible`, `lsi` | `modalitySteps`, `stepParams` |
| entry | One runs-sheet item. A list value is a grid axis, not yet expanded. | `route: gex:pca, name: pca_grid, hvg_n_top_genes: [2000, 5000]` | `runSpecs` |
| spec | One grid point of an entry: its name, route, resolved parameters, dataset patterns and each step's task name. Not tied to a dataset yet. | `pca_grid-01` | `gridPoints`, `RunSpec` |
| run | One spec on one dataset, carrying what later steps need: the counts object, `nnz`, the batch count, the folder and the dataset's run count. | `atlas.gex.pca_grid-01` | `main.nf` STEP 4, `Run` |
| task name | `<step>[-NN]`. Specs that agree on a step's parameters, and on those of every step before it, get the same name. | `pca-02` | `nameTasks` |
| task | One process call: one step on one dataset. Every run whose spec has that task name uses it. | `atlas.gex.pca-02` | EMBED_* |
| embedding | A run's result: a slim `.h5ad` with the cell names and one obsm entry, from the run's last task. Runs that share the task share the file. | `atlas.gex.pca-01.pca.h5ad` | `Embedding` |
| `n_runs` | How many runs a unit has. Steps that gather a unit's runs (`groupBy`) start as soon as that many have arrived. | 5 for `atlas.gex`, 7 for `atlas.shared` | `Run`, `Embedding`, `Neighbors`, `Umap` |
| baseline | scib's unintegrated reference for PCR comparison, one per modality, on datasets with two or more batches. Not a run: no figures, no table row. | `pca_baseline`, `lsi_baseline` | `baselineRuns`, `baselineSpecs` |
| engine | `cpu` or `gpu`, resolved per step. Part of a step's parameters, so a CPU and a GPU run never share a task. It picks the step's module: `SCANPY_PCA` or `RAPIDSSINGLECELL_PCA`, for example. | `gpu` | `resolveEngine` |
| graph | A run's kNN graph: a slim `.h5ad` with the cell names and obsp connectivities and distances, from its embedding task. Published as two npz files. | `atlas.gex.pca-01.neighbors.neighbors.h5ad` | NEIGHBORS, `Neighbors` |
| slim object | One per unit: its obs and every run's embedding, UMAP and t-SNE in obsm, no counts or graphs. Not published for a shared folder, whose two objects hold their runs' entries next to the counts. | `atlas.gex.embeddings.h5ad` | ASSEMBLE, `Master` |
| listing | One per unit and kind of entry (embeddings, neighbors, umap, tsne): a CSV and a JSON, a row per run with its route or embedding, task, parameters and step summaries. | `embeddings/embeddings.csv` | ASSEMBLE, `Master` |
| folder | A dataset's output folder, relative to `--outdir`, set once by `membersOf` and carried by every record after it. | `atlas/gex`, `samples/S1/gex`, `atlas` | `dir`, `shared` |

## One sample, from its rows to its files

Sample `S1`, followed on its RNA side. Its ATAC side goes the same way into `S1.atac`, `atlas.atac` and their shared
cells.

| Workflow | Operator or process | Gives | Id | File |
|---|---|---|---|---|
| samplesheet | rows 1 and 4 | two rows: dataset empty, and dataset `atlas` | `S1` | `/data/S1/gex.h5ad`, `atac.h5ad`, `cells.csv` |
| main.nf | `checkRows`, `membersOf` | four members, one per row and modality, each with its own-cell folder and its shared folder | `S1.gex`, `S1.atac`, and `atlas.gex`'s and `atlas.atac`'s | folders `samples/S1/gex`, `samples/S1/atac`, `atlas/gex`, `atlas/atac`; shared `samples/S1`, `atlas` |
| INGEST | ADATA_ATTACHOBS (`cells.csv`) | one Assay per modality, once | `S1.gex`, `S1.atac` | `S1.gex.h5ad` |
| DATASETS | the assay as it is, then ANNDATA_INSPECT | the dataset of S1 alone | `S1.gex` | `S1.gex.h5ad`, `S1.gex.inspect.json` |
| DATASETS | ADATA_CONCAT with `S2.gex` and `S3.gex`, then ANNDATA_INSPECT | the pooled dataset | `atlas.gex` | `atlas.gex.h5ad` |
| SHARED | ANNDATA_INTERSECT with `S1.atac`, then ANNDATA_INSPECT | S1's shared cells, one dataset per modality | `S1.shared.gex`, `S1.shared.atac` | `S1.shared.gex.h5ad`, `S1.shared.atac.h5ad` |
| main.nf | STEP 4 | 5 runs on its own cells, 5 on the shared cells | `S1.gex.pca` … `S1.gex.pca_grid-04`, `S1.shared.gex.pca` … | |
| EMBED_GEX | SCANPY_LOG1PNORM | 1 task per dataset: every gene | `S1.gex.log1pnorm` | `S1.gex.log1pnorm.log1pnorm.h5ad` |
| EMBED_GEX | SCANPY_HVG_AFTER | 2 tasks: the selected genes of the normalised object | `S1.gex.hvg-01`, `-02` | `S1.gex.hvg-01.hvg.h5ad` |
| EMBED_GEX | SCANPY_PCA (`--engine auto`: PCA on CPU) | 4 tasks, each on its HVG task's matrix | `S1.gex.pca-01` … `-04` | `S1.gex.pca-01.pca.h5ad` |
| EMBED_GEX | join back to the runs | 5 embeddings; `pca` and `pca_grid-04` both point at `pca-01`'s file | `S1.gex.pca`, … | `S1.gex.pca-01.pca.h5ad` |
| NEIGHBORS | RAPIDSSINGLECELL_NEIGHBORS (`auto`: GPU) | 4 graph tasks, fanned back out to 5 runs | `S1.gex.pca-01.neighbors` | `S1.gex.pca-01.neighbors.neighbors.h5ad` |
| VISUALISE | RAPIDSSINGLECELL_UMAP (`auto`: GPU) | 4 UMAP tasks, each from its embedding and graph, fanned back out to 5 runs | `S1.gex.pca-01.umap` | `S1.gex.pca-01.umap.umap.h5ad` |
| VISUALISE | CUML_TSNE (`auto`: GPU) | 4 t-SNE tasks, each from its embedding, fanned back out to 5 runs | `S1.gex.pca-01.tsne` | `S1.gex.pca-01.tsne.tsne.h5ad` |
| VISUALISE | SCANPY_PLOTEMBEDDING | the folder's figures per method, coloured by `celltype` only (one batch) | `S1.gex.umap`, `S1.gex.tsne` | `umap/celltype.png`, `umap/celltype/pca.png` … `umap/celltype/pca_grid-04.png` (6 each) |
| EVALUATE | none | no scores: `S1.gex` has one batch | | |
| ASSEMBLE | ANNDATA_ASSEMBLE_EMBEDDINGS | the slim object, its four listings, the numpy and npz files | `S1.gex` | `S1.gex.embeddings.h5ad`, `runs/pca.npy`, `connectivities/pca.npz`, … |
| ASSEMBLE | STEP 5 | the 2 matrices the PCAs read, and their listing | `S1.gex.hvg-01`, `-02` | `processed/tasks/hvg-01.h5ad`, `processed/processed.csv` |

The shared cells' runs take the same steps, with ids under `S1.shared.gex` and `S1.shared.atac`, and are gathered in
one folder, `S1.shared`: one listing and one figure per method and colour with 6 runs (the 5 RNA runs and `lsi`), and no slim
object, but each object with its own runs' obsm entries (ANNDATA_ASSEMBLE_SHARED).

Published under `results/samples/S1/gex/`:

```
S1.gex.h5ad, S1.gex.inspect.json            the dataset
S1.gex.embeddings.h5ad                      obs, and X_<run>, X_umap_<run> and X_tsne_<run> for the 5 runs
obs_names.txt                               the row order of every .npy and .npz file
embeddings/embeddings.csv, embeddings.json, neighbors/neighbors.csv, neighbors.json
lowdim/umap.csv, umap.json, tsne.csv, tsne.json
embeddings/runs/<run>.npy, lowdim/umap/<run>.npy, lowdim/tsne/<run>.npy   5 runs each (pca and pca_grid-04 hold
                                            the same values)
processed/processed.csv, tasks/hvg-01.h5ad, tasks/hvg-02.h5ad   the log-normalised genes the PCAs read
neighbors/connectivities/<run>.npz, neighbors/distances/<run>.npz
plots/umap/celltype.png, celltype/<run>.png, and the same in plots/tsne/
```

and under `results/samples/S1/`:

```
S1.shared.gex.h5ad, S1.shared.gex.inspect.json    the shared cells' RNA, with X_<run>, X_umap_<run> and X_tsne_<run>
                                                  of the 5 RNA runs
S1.shared.atac.h5ad, S1.shared.atac.inspect.json  their ATAC, with X_lsi, X_umap_lsi and X_tsne_lsi
obs_names.txt                               one cell order for both modalities
embeddings/, neighbors/, lowdim/            listings and files of the 6 runs
processed/processed.csv, tasks/hvg-01.h5ad, tasks/hvg-02.h5ad, tasks/tfidf.h5ad
plots/umap/celltype.png, celltype/<run>.png, and the same in plots/tsne/
```

S1 has rows in `index/datasets.csv` for `S1.gex`, `S1.atac`, `S1.shared.gex` and `S1.shared.atac`, and `index/embeddings.csv`
has a row per run of each. `runs.csv`, at the top, lists specs, not runs, so its rows name no dataset. S1's cells also
appear in `results/atlas/gex/`, `results/atlas/atac/` and `results/atlas/`, the folders with a `scib/` folder.
