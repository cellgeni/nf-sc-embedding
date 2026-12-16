# Data flow

How the channels change inside each workflow, on one running example. Every workflow's comments give:

- the schema of every channel it takes, makes and emits (field, type, where it comes from, example);
- what each operator does, and how many items it leaves on the running example;
- the input and output record of each process it calls.

| Workflow | File | What it does |
|---|---|---|
| main | [`main.nf`](../main.nf) | Reads the samplesheet and the runs sheet, plans the runs, publishes the results |
| SC_EMBEDDING | [`workflows/sc_embedding.nf`](../workflows/sc_embedding.nf) | Calls the subworkflows below, makes each dataset's runs, assembles one object per dataset |
| INGEST | [`subworkflows/local/ingest/main.nf`](../subworkflows/local/ingest/main.nf) | One AnnData per sample and modality: 10x inputs converted, cell metadata attached |
| DATASETS | [`subworkflows/local/datasets/main.nf`](../subworkflows/local/datasets/main.nf) | Single samples, pooled samples and split objects, each inspected |
| EMBED_RNA | [`subworkflows/local/embed_rna/main.nf`](../subworkflows/local/embed_rna/main.nf) | `rna:pca`: one embedding per run, tasks shared between runs |
| EMBED_ATAC | [`subworkflows/local/embed_atac/main.nf`](../subworkflows/local/embed_atac/main.nf) | `atac:lsi` and `atac:spectral`, the same way |
| VISUALISE | [`subworkflows/local/visualise/main.nf`](../subworkflows/local/visualise/main.nf) | A UMAP per embedding task, the figures of each dataset |
| EVALUATE | [`subworkflows/local/evaluate/main.nf`](../subworkflows/local/evaluate/main.nf) | scib-metrics per run, one table per dataset |

A drawn version, one tab per workflow with an overview level and a level per transformation, is being piloted
alongside; where it will live is still open.

## Running example

[`examples/samplesheet.csv`](../examples/samplesheet.csv) with [`examples/runs.yml`](../examples/runs.yml), plus
`--scib --label_key celltype --assemble` so that every step runs. The pbmc object is taken to hold two donors, D1
and D2.

| Dataset | Samples | Made by | Batches | Runs |
|---|---|---|---|---|
| `S1.rna`, `S1.atac` | S1 | S1's objects, with its `cells.csv` attached | 1 | 5; 1 (`lsi`) |
| `S2.rna`, `S2.atac` | S2 | converted from the Cell Ranger ARC `.h5` | 1 | 5; 1 (`lsi`) |
| `S3.rna` | S3 | converted from the mtx folder | 1 | 5 |
| `atlas.rna` | S1, S2, S3 | concatenated | 3 | 5 |
| `atlas.atac` | S1, S2 | concatenated (S3 has no ATAC file) | 2 | 2 (`lsi`, `spectral`) |
| `pbmc.D1.rna`, `pbmc.D2.rna` | pbmc | pbmc's object cut by obs `donor` | 1 | 6 each (with `pca_scaled`) |

The RNA runs on `atlas.rna`, and the tasks they share:

| Run | `hvg_n_top_genes` | `pca_n_comps` | Preprocess task | PCA task |
|---|---|---|---|---|
| `pca` | 2000 | 50 | `preprocess-01` | `pca-01` |
| `pca_grid-01` | 2000 | 30 | `preprocess-01` | `pca-02` |
| `pca_grid-02` | 2000 | 50 | `preprocess-01` | `pca-01` |
| `pca_grid-03` | 5000 | 30 | `preprocess-02` | `pca-03` |
| `pca_grid-04` | 5000 | 50 | `preprocess-02` | `pca-04` |

On `atlas.atac`, `lsi` runs the task `lsi`, and `spectral` the tasks `selectfeatures` and `spectral`. A task name is
numbered only when its step has more than one distinct setting in the runs sheet.

| Item | Id | Example |
|---|---|---|
| sample | `<id>` | `S1` |
| assay | `<sample>.<modality>` | `S1.rna` |
| dataset | `<name>.<modality>` | `atlas.rna`, `pbmc.D1.rna` |
| run | `<dataset>.<run>` | `atlas.rna.pca_grid-01` |
| task | `<dataset>.<task name>` | `atlas.rna.pca-02` |
| UMAP task | `<embedding task>.umap` | `atlas.rna.pca-02.umap` |

The task names come from the pipeline's planner (`buildSpecs` in `workflows/routes.nf`); `.dev/flow/specs_all.nf`
prints them, with every step's arguments, for a runs sheet.

## Glossary

The plan (`groups`, `specs`) is worked out in `main.nf` before any task starts; everything else is a channel item.

| Term | What it is | Example | Code |
|---|---|---|---|
| sample | One samplesheet `id`. Rows that repeat it name the same files and become one Sample. | `S1` | `sampleFiles`, `Sample` |
| assay | One modality of one sample, ingested: converted from 10x, cell metadata attached, or the input as it is. | `S1.rna` | INGEST, `Assay` |
| dataset group | The plan of one dataset: its name, modality, samples and `split_by`. One per `dataset` value and modality. | `atlas rna [S1, S2, S3]` | `datasetGroups`, `groups` |
| dataset | The cells one set of embeddings is computed on: one assay as it is, several concatenated, or one part of a split. | `atlas.rna`, `pbmc.D1.rna` | DATASETS, `Dataset` |
| route | A chain of steps for one modality. | `rna:pca` = preprocess → pca | `routeSteps` |
| step | One process in a route. It declares the parameters it reads. | `preprocess`, `pca`, `lsi` | `stepParams` |
| entry | One runs-sheet row, or one route from `--rna_routes`/`--atac_routes`. A list value is a grid axis, not yet expanded. | `route: rna:pca, name: pca_grid, hvg_n_top_genes: [2000, 5000], pca_n_comps: [30, 50]` | `entriesFromRows` |
| spec | One grid point of an entry: its name, route, resolved parameters, dataset patterns and the task name of each step. It is not tied to a dataset yet. | `pca_grid-01` | `buildSpecs`, `specs` |
| run | One spec on one dataset. | `atlas.rna.pca_grid-01` | `runsFor`, `Run` |
| task name | `<step>[-NN]`. Specs that agree on a step's parameters, and on those of every step before it, get the same name. | `pca-02` | `buildSpecs` |
| task | One process call: one step on one dataset. Every run whose spec has that task name uses it. | `atlas.rna.pca-02` | `taskId` |
| embedding | A run's result: a slim `.h5ad` with the cell names and one obsm key, from the run's last task. Runs that share the task share the file. | `atlas.rna.pca-02.pca.h5ad`, key `X_pca` | `Embedding` |
| run count | How many runs a dataset has. Steps that gather a dataset's runs start as soon as that many have arrived. | `atlas.rna 5` | `sizes`, `RunCount` |
| UMAP task | The UMAP of one embedding task, shared by the runs that share the task. | `atlas.rna.pca-02.umap` | VISUALISE |
| baseline | The run scib's PCR comparison measures every run of a dataset against: one per modality. | `rna: pca`, `atac: lsi` | `baselines` |
| engine | `cpu` or `gpu`, resolved per step (`auto` picks the GPU where it gains most). It is part of a step's parameters, so a CPU and a GPU run never share a task. | `gpu` | `resolveEngine`, `meta.engine` |

## One sample, from its row to its files

Sample `S1`, followed on its RNA side. Its ATAC side goes the same way into `S1.atac` and `atlas.atac`.

| Workflow | Operator or process | Gives | Id | File |
|---|---|---|---|---|
| samplesheet | rows 1 and 4 | two rows: dataset empty, and dataset `atlas` | `S1` | `/data/S1/gex.h5ad`, `atac.h5ad`, `cells.csv` |
| main.nf | `sampleFiles` | one Sample (the rows name the same files) | `S1` | the same three |
| main.nf | `datasetGroups` | four dataset groups that name S1 | `S1 rna`, `S1 atac`, `atlas rna`, `atlas atac` | |
| INGEST | ADATA_ATTACHOBS (`cells.csv`) | one Assay per modality | `S1.rna`, `S1.atac` | `S1.rna.h5ad` |
| DATASETS | the assay as it is, then ANNDATA_INSPECT | the dataset of S1 alone | `S1.rna` | `S1.rna.h5ad`, `S1.rna.inspect.json` |
| DATASETS | ADATA_CONCAT with `S2.rna` and `S3.rna`, then ANNDATA_INSPECT | the pooled dataset | `atlas.rna` | `atlas.rna.h5ad` |
| SC_EMBEDDING | `runsFor` | 5 runs | `S1.rna.pca`, `S1.rna.pca_grid-01` … `-04` | |
| EMBED_RNA | SCANPY_PREPROCESS | 2 tasks | `S1.rna.preprocess-01`, `-02` | `S1.rna.preprocess-01.preprocess.h5ad` |
| EMBED_RNA | SCANPY_PCA | 4 tasks | `S1.rna.pca-01` … `-04` | `S1.rna.pca-01.pca.h5ad` |
| EMBED_RNA | join back to the runs | 5 embeddings; `pca` and `pca_grid-02` both point at `pca-01`'s file | `S1.rna.pca`, … | `S1.rna.pca-01.pca.h5ad` |
| VISUALISE | SCANPY_UMAP | 4 UMAP tasks, fanned back out to 5 runs | `S1.rna.pca-01.umap` | `S1.rna.pca-01.umap.umap.h5ad` |
| VISUALISE | SCANPY_PLOTEMBEDDING | the dataset's figures, coloured by `celltype` only (one batch) | `S1.rna` | `pca.celltype.png` … `compare.celltype.png` (6) |
| EVALUATE | none | no scores: `S1.rna` has one batch, so only `atlas.rna` is scored | | |
| SC_EMBEDDING | ANNDATA_ASSEMBLE | one object with every run's embedding and UMAP | `S1.rna` | `S1.rna.h5ad` (in its work folder) |

Published under `results/S1.rna/`:

```
S1.rna.h5ad, S1.rna.inspect.json            the dataset (ingest wrote it, so it is published)
embeddings/<run>.h5ad, <run>.json           5 runs: pca, pca_grid-01 … pca_grid-04
umap/<run>.h5ad                             5 runs (pca and pca_grid-02 are the same UMAP)
plots/<run>.celltype.png, compare.celltype.png
S1.rna.assembled.h5ad
```

and one row in `datasets.csv` and `assembled.csv`, and five in `embeddings.csv`. `runs.csv` lists specs, not runs,
so its rows name no dataset. S1's cells also appear in `results/atlas.rna/`, the only one of its datasets with a
`scib/` folder.
