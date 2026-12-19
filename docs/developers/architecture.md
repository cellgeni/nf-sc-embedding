---
title: Architecture
parent: Developers
nav_order: 1
---

# Architecture
{: .no_toc }

Status: design approved on 2026-12-08; phases 0–2 implemented on `dev` (the routes nf-metacells had, datasets, runs
with grids, engines, figures, scib-metrics), then reworked by the 2026 pipeline review (records carried end to end,
an includable `main.nf`, per-dataset folders, numpy files, starting from embeddings). This page is the design that
new code follows, and the roadmap at the end tracks progress.

1. TOC
{:toc}

## Why this pipeline exists

nf-metacells computed its own representations: nine step modules, a custom on-disk I/O format and 15 copies of a
shared Python helper. That layer was the main source of nf-metacells' complexity. nf-sc-embedding takes it over and
widens it:

- **Embeddings** for gex, atac and multiome data, for single samples or for pooled datasets, with
  hyperparameter grids.
- **Plots**, optional, with scanpy.
- **Scores**, optional: scib-metrics for pooled datasets.

nf-metacells then only builds metacells from embeddings it is given.

### Decisions

- **Modules** follow the nf-core typed-records proposal (nf-co.re blog, 18 Nov 2026). Named pipeline record types
  live in `workflows/types.nf`: few of them, ordered along the pipeline.
- **First release:** the routes nf-metacells has today (gex PCA, atac LSI, atac spectral) plus all the
  infrastructure. Harmony and regress_out came in 0.2.0, as steps (`integrate`, `regress`); NMF, scVI and ResolVI
  follow in later releases.
- **Data between steps:** a *prepared* `.h5ad` and a *slim embedding* `.h5ad`, both standard AnnData. There is no
  custom format and no shared I/O library.
- **Hyperparameter grids** are supported, as in tic-4101 (36 scVI configurations) and tic-3970 (96 ResolVI runs).
- **No scopes.** A samplesheet `dataset` column groups samples. Per-sample processing is a dataset of one sample;
  pooled processing is a dataset of many. A sample may belong to several datasets.
- **A pooled dataset's embedding is one `.h5ad`.** It is assumed to be integrated, and is never split per sample.
- **scib runs only on datasets with at least two batches.** Per-sample datasets get plots, for QC, but no scib.
- **Engine:** a global `--engine` plus per-tool overrides.

## Lessons from earlier pipelines

| Seen in | Lesson | Design consequence |
|---|---|---|
| tic-4101 | Embeddings were subset by row position against a different object; graph_connectivity was 0.19 instead of about 0.80, with no error | Every embedding file carries obs_names. Steps align by name and fail on any mismatch |
| tic-3970 | Each run wrote two full h5ad copies plus vector PDFs: 1.6 TB in total | Runs write only slim embeddings (cell names, obsm, parameters) and rasterised PNGs, gathered into one slim object per dataset. A copy of the counts with every embedding only on request (`--assemble`) |
| tic-3970 | ResolVI reads `obsm['X_spatial']`. One spatial graph spanned slides with separate coordinate frames | `--spatial_key` and `--slice_key`; a spatial run stops the launch when its dataset has no coordinates, and every spatial method finds neighbours within a section [0.5.0] |
| tic-3970 | X was log-normalised a second time | Recipes read an explicit counts key and check for integer counts. X is never assumed to hold counts |
| tic-4101 | scvi-tools 1.1.2 → 1.3.2 reordered the scib ranking; scib-metrics 0.5.7 replaced `silhouette_batch` with `bras` | Tool versions are pinned per image and recorded in every run's JSON and in `scib.csv` |
| tic-4101 | scib on GPU is 14–20× faster. PCA scib never finished on CPU at 1.3M cells. Silhouette metrics take 85% of the time; k-means memory grows with the number of labels; pcr_comparison fails on fragmented GPU memory | scib runs on a stratified subsample (`--scib_fraction`) and defaults to GPU. pcr_comparison is its own pass. Very many labels trigger a warning. Results are written per metric as they finish |
| tic-4101 | jax fell back to CPU without any error. LSF `gmem` reserves GPU memory but does not limit it | Modules check the device when asked for a GPU and fail otherwise. The jax memory fraction is set from the reserved gmem |
| tic-4101, tic-3970 | scVI and ResolVI use 1–2 GB of GPU memory. DataLoader workers gave no speed-up and inflated host memory. Runs took 1–20 h each | GPU memory is requested per tool: small for scvi-tools, ≥ 40000 MB for RAPIDS. Workers default to 0. Batch size is a param |
| tic-4101 | Retrying exit codes 130–145 with more memory also retried run-time-limit kills. Pinning a GPU model by name left jobs pending for about 16 h. Float params renamed output folders (`1.0E-4`) | A time-limit kill (LSF exit 140) moves to a longer queue instead of getting more memory. GPU models are never pinned. Run ids never contain formatted values |
| tic-3970, tic-4101 | UMAP, Leiden and scib take hours on CPU at 2–4M cells (Leiden hit 48 h) and minutes on GPU | `--engine auto` sends neighbors/UMAP and scib to the GPU |
| nf-cluster | GPU choice hard-wired per process; nested param maps; publish name collisions; processes included but never called; TODO nf-tests | Engine params, flat typed params, unique ids, the `output {}` block, strict lint, snapshot tests |
| nf-cluster | Moving X onto the GPU overflows cuSPARSE when nnz ≥ 2^31 | UMAP and plots read only the slim embedding. GPU paths that do use X refuse nnz ≥ 2^31 |
| nf-metacells | A custom I/O contract, join-back wiring, Sanger farm settings as the defaults, resources set per process name | Standard AnnData, `meta` passed through modules, a `sanger` profile, resource labels |

## Inputs, datasets and batches

The samplesheet (`--input`) has the columns `id, dataset, gex, atac, metadata, split_by`:

- **`id`** names a sample, and each row is one input object. `gex` and `atac` take `.h5ad`, `.zarr`, a 10x `.h5`
  or an mtx folder.
- **`dataset`** is optional and defaults to `id`. All rows with the same `dataset` value are processed together as
  one *dataset*.
- **`split_by`** is optional and names an obs column. The row's object is cut into one dataset per value of that
  column, named `<dataset>.<value>`, with `adata split`. This is how one large multi-sample `.h5ad` is processed per
  sample.

| Goal | Samplesheet |
|---|---|
| Per input file (nf-metacells without integration, per-sample QC) | Rows with no `dataset`: each sample is its own dataset |
| Pooled and integrated (nf-metacells with integration, clustering, visualisation) | Every row has `dataset=atlas`: one dataset of all cells |
| Both in one run | Each sample listed twice: once with `dataset` empty and once with `dataset=atlas` |
| One whole-dataset `.h5ad` | One row as it is, or with `split_by=sample` for per-sample datasets |

- **Ingest** runs once per sample `id`, with the typed `adata/convert` and `adata/attachobs` modules ported from
  nf-metacells. Rows that repeat an `id` must name the same files. Barcodes are made unique once
  (`--barcode_delimiter`), so every dataset refers to the same cell names.
- **Datasets of several rows** are concatenated with `adata concat --label sample`. A single-row dataset is used as
  it is. Planned, not written: above a size threshold, the registry module `cellgeni/anndata/concatondisk`.
- **Batch:** `--batch_key` defaults to `sample`, the column that concat adds. Set it for objects that carry their own
  batch column.
  - A dataset with fewer than two batch values runs no integration routes (with a warning) and no scib.
  - Joint multiome routes combine modalities, not batches, so they run on any dataset.
- **Other keys:** `--label_key` (default `celltype`: for scib, and a default plot colour), `--gex_counts_key`, `--atac_counts_key`,
  and `--spatial_key` (default `spatial`) and `--slice_key` (default `sample`) for the spatial routes.
- **Multiome datasets** (rows giving both modalities): `--multiome_mode` (default `shared`) embeds each modality on
  the cells both share (`shared`), on its own cells (`independent`), or both (`all`). The shared cells are two
  datasets, `<name>.shared.gex` and `<name>.shared.atac`, cut by ANNDATA_INTERSECT to the cell names the two objects
  share, in the gex object's order, and gathered in one folder (their *unit*, `<name>.shared`): one listing, one
  figure set and one scib table for the runs of both. Under `shared`, a multiome dataset with a sample that gives
  one modality stops the launch; under `all`, such samples are left out of the shared cells with a warning. Joint
  routes (WNN, MOFA+, the joint spectral, from 0.3.0; MultiVI later) read the shared cells.

## Routes and runs

A **route** names an embedding: `<modality>:<reduction>` → `[+<integration>]`. Each of its runs chains the steps
before it from a catalogue: a normalisation and a feature selection, in either order (the runs sheet's `normalize`,
`select` and `select_on`, phase 12), then the reduction. A **run** is one route with one chain and one set of
resolved hyperparameters.

| Route | Default steps | CPU | GPU | Phase |
|---|---|---|---|---|
| `gex:pca` | log1pnorm (normalise → log1p) → HVG → PCA | scanpy | PCA: rapids-singlecell | 1; steps split in 12 |
| `atac:lsi` | accessible (select_features) → TF-IDF (muon's formula, ported) → SVD | snapATAC2, NumPy, then scipy | SVD: CuPy | 1; steps split in 12 |
| `atac:spectral` | accessible → TF-IDF → spectral (snapATAC2's, feature weights of one; ported) | snapATAC2 | spectral: CuPy port | 1; TF-IDF input in 12 |
| `gex:pca`, `regress: <columns>` | log1pnorm → HVG → `regress_out` → PCA | scanpy | rapids-singlecell | 0.2.0 |
| any route, `integrate: harmony` | the route's steps → Harmony on `harmony_batch_key` | harmonypy | `rsc.pp.harmony_integrate` | 0.2.0 |
| `multiome:wnn` | a gex run's and an atac run's embeddings → WNN graph (muon), and its spectral embedding | muon | none | 0.3.0 |
| `multiome:mofa` | the matrices those runs' embeddings read → MOFA+ factors | mofapy2 | none | 0.3.0 |
| `multiome:spectral` | the counts in those runs' features → snapATAC2's `multi_spectral` | snapATAC2 | none | 0.3.0 |
| `gex:nmf` | Log-normalised and unscaled, so the input stays non-negative → NMF | scikit-learn (MiniBatch)NMF | CuPy multiplicative updates (cuML has no NMF) | 3 |
| `gex:scvi` | the counts, in the genes of the step before it (by default log1pnorm → HVG, the PCA's) → scVI | scvi-tools | scvi-tools (one image) | 0.4.0 |
| `gex:scanvi` | as `gex:scvi` → scVI → scANVI with the labels, continuing that model | scvi-tools | scvi-tools | 0.4.0 |
| `atac:peakvi` | the counts of the accessible peaks → PeakVI | scvi-tools | scvi-tools | 0.4.0 |
| `multiome:multivi` | the counts in a gex run's and an atac run's features → MultiVI | scvi-tools | scvi-tools | 0.4.0 |
| `gex:resolvi` | every gene's counts and the coordinates → ResolVI, neighbours per section | scvi-tools | scvi-tools | 0.5.0 |
| `gex:scviva` | as `gex:scvi` (every gene) → scVI → scVIVA with the labels' niches, from that model's embedding | scvi-tools | scvi-tools | 0.5.0 |
| `gex:banksy` | log1pnorm (every gene) and the coordinates → BANKSY matrix → PCA | pybanksy, scikit-learn | none | 0.5.0 |

### Choosing runs

- **The runs sheet** (`--runs runs.yml`, required) is validated against `assets/schema_runs.json`. An entry with
  only `route` runs that route on every dataset of its modality with the flat tool params (`--pca_n_comps 50`, …).
- **Grids:** a list value is an axis:

  ```yaml
  - route: gex:pca
    hvg_n_top_genes: [2000, 5000]     # a list is a grid axis
    pca_n_comps: 50                   # a scalar is fixed
  - route: gex:scvi                   # phase 18
    name: scvi_grid
    datasets: [atlas]                 # only these datasets (glob patterns)
    scvi_n_latent: [26, 28, 30]
    scvi_n_hidden: [512, 1024]
    scvi_gene_likelihood: [zinb, nb]
    scvi_engine: gpu
  - route: atac:lsi
    lsi_n_comps: [30, 50]
  ```

  - Keys are the flat param names, so the command line and the sheet share one vocabulary and one schema.
  - Each entry expands to the cartesian product of its lists. Missing keys fall back to the flat params.
  - `datasets` limits an entry to some datasets, so a 96-run grid on a pooled dataset does not also run once per
    sample.
  - The sheet and the samplesheet must name the same modalities. `--scib` adds a baseline (`pca_baseline`,
    `lsi_baseline`, reserved names) on the datasets it scores: a hidden reference for PCR comparison, not a run.
  - The log prints the number of tasks per stage before any work starts.
- **Run ids** are `<dataset>.<name>[-NN]`, numbered in sheet order. `runs.csv`, at the top of the results, maps
  every run name to its route and every resolved value. Parameter values never appear in names.

### Shared steps run once

Routes are paths through one step tree; no route owns its steps. The tree as planned in phase 3 (NMF, scVI and
ResolVI are still to come; Harmony and the regression are the runs sheet's `integrate` and `regress` since 0.2.0).

- **Task keys:** each task's key is its dataset, the params its step reads, and the key of the step before it.
- **Deduplication:** runs are reduced to unique keys before a module is called. The output then fans back out to
  every run with that key.
- **Ingest** is keyed by sample, so it is shared by every dataset that includes the sample.

```
gex: dataset counts object
 ├─ LOG1PNORM  every gene                                   key: log1pnorm_*
 │   └─ HVG  the selected genes of the normalised X         +hvg_*
 │       ├─ PCA                                             +pca_*        → gex:pca (default steps)
 │       │   └─ HARMONY                                     +harmony_*    → gex:pca, integrate harmony
 │       ├─ REGRESS  regress_out                            +regress      (its own step: costly)
 │       │   └─ PCA (→ HARMONY)                                           → gex:pca, regress <columns>
 │       └─ NMF  on the log-normalised X                    +nmf_*        → gex:nmf(+harmony)
 └─ HVG  on the counts (seurat_v3 flavours): a gene mask     key: hvg_*
     ├─ LOG1PNORM  the selected genes, totals over every gene  +log1pnorm_*
     │   └─ PCA                                             +pca_*        → gex:pca, select_on counts
     ├─ PCA  of the selected genes' counts                  +pca_*        → gex:pca, normalize none
     ├─ SCVI  on the selected genes' counts                 +scvi_*       → gex:scvi
     │   └─ SCVIVA  + coordinates, labels, scVI's embedding  +scviva_*    → gex:scviva
     └─ RESOLVI  the same, + coordinates                     +resolvi_*    → gex:resolvi
     (the spatial routes select no gene by default: their steps hang off the counts object, and BANKSY off
      LOG1PNORM of every gene)
atac: dataset counts object
 ├─ ACCESSIBLE  on the counts: a peak mask                  key: accessible_*
 │   ├─ TFIDF  the selected peaks, totals over every peak   +tfidf_*
 │   │   ├─ LSI  SVD                                        +lsi_*        → atac:lsi (default steps)
 │   │   │   └─ HARMONY                                     +harmony_*    → atac:lsi, integrate harmony
 │   │   └─ SPECTRAL                                        +spectral_*   → atac:spectral (default steps)
 │   ├─ LSI, SPECTRAL  of the selected peaks' counts                      → normalize none
 │   └─ PEAKVI  later                                                     → atac:peakvi
 └─ TFIDF  every peak                                       key: tfidf_*
     └─ ACCESSIBLE  the selected peaks of the TF-IDF        +accessible_*
         └─ LSI, SPECTRAL                                                 → select_on normalized
```

- **Example:** a `gex:pca` entry with `integrate: [none, harmony]` runs one LOG1PNORM, one HVG, one PCA (used by
  both runs) and one HARMONY per dataset.
- **Example:** `hvg_n_top_genes [2000, 5000]` × `harmony_theta [1, 2]` runs one LOG1PNORM, two HVG, two PCA and four
  HARMONY tasks.
- **Reuse needs equal values and equal order.** All routes share one default HVG setting. A route that asks for its
  own (say `seurat_v3` on the counts for scVI) gets its own HVG task, and an HVG on the counts never shares a task
  with one on the normalised values.

### Adding a route

- A module, if the tool is new.
- The route's embedding and default steps (`routeEmbedding`, `routeDefaults`), the params its step reads
  (`stepParams`), and their pipeline-wide values in `main.nf`'s `defaults` map.
- An `*Args` builder in `workflows/routes.nf`.
- A branch in `embed_<modality>`.
- The params block, `nextflow_schema.json` and `assets/schema_runs.json`.

A new normalisation or selection is a value in `modalitySteps` and a stage in its modality's embed workflow, which
reads the product of the step before it.

Plots, scib, assembly and publishing need no change.

## Pipeline flow

What the code does today. Stages that are planned, not written, are marked with their phase.

```
main.nf        --runs → specs (RunSpec: grids expanded, task names; runSpecs in workflows/routes.nf)
               --input (a channel of Row records) → rows, checked against each other and the runs (checkRows)
               → members (one per row and modality: membersOf)
               or --embeddings (a channel of EmbeddingInput records, without --input and --runs) → rows, checked
               against each other (checkEmbeddingRows) → imported (one per row: importedOf); specs are then only
               the scib baselines (baselineSpecs)
 ├ FROM_EMBEDDINGS  --embeddings: per dataset, ANNDATA_INSPECT and ANNDATA_ASSEMBLE_IMPORTED (a slim object of
 │             its cells with each row's embedding, X_<run>); gives the Dataset and Embedding records that
 │             DATASETS and EMBED_* give in a full run, so the steps below are the same
 ├ INGEST      per sample and modality: ADATA_CONVERT (10x → .h5ad, cell names) → ADATA_ATTACHOBS (cell metadata)
 ├ DATASETS    per dataset, once its own members are ingested: one assay as it is | ADATA_CONCAT (several samples,
 │             in samplesheet order) | ADATA_SPLIT (split_by), then ANNDATA_INSPECT (cells, batches, stored values)
 ├ SHARED      --multiome_mode shared or all, per multiome dataset: ANNDATA_INTERSECT (gex and atac cut to the cells
 │             they share, in one order), then ANNDATA_INSPECT; two datasets in one unit
 ├ runs        per dataset: one Run per spec that applies to it, carrying the dataset's object, nnz, batch count,
 │             unit and the unit's run count; a dataset a spatial run applies to must have coordinates
 │             (ANNDATA_INSPECT counts their columns), or the launch stops [0.5.0]
 ├ EMBED_GEX   per run's chain, one task per distinct setting and steps before it: SCANPY_HVG_BEFORE (a mask,
 │             select_on counts) → SCANPY_LOG1PNORM → SCANPY_HVG_AFTER (select_on normalized) → SCANPY_PCA |
 │             RAPIDSSINGLECELL_PCA (by the task's engine); SCANPY_PEARSONRESIDUALS or SCANPY_PFLOG in
 │             SCANPY_LOG1PNORM's place (normalize), after a selection on the counts only [0.6.0]
 │             SCANPY_REGRESSOUT | RAPIDSSINGLECELL_REGRESSOUT before the PCA (regress) [0.2.0]; gex:nmf,
 │             gex:scvi, gex:scanvi [0.4.0]; SCVITOOLS_RESOLVI, SCVITOOLS_SCVIVA (after SCVITOOLS_SCVI),
 │             PYBANKSY_BANKSY [0.5.0]
 ├ EMBED_ATAC  the same for both routes: SNAPATAC2_SELECTFEATURES_BEFORE (a mask) → ATAC_TFIDF →
 │             SNAPATAC2_SELECTFEATURES_AFTER (--subset) → ATAC_LSI | CUPY_LSI or SNAPATAC2_SPECTRAL |
 │             CUPY_SPECTRAL (by the task's engine); the routes share every step before the embedding
 │             atac:peakvi [later]
 ├ INTEGRATE   integrate: harmony, per embedding task: HARMONYPY_HARMONY | RAPIDSSINGLECELL_HARMONY (by the
 │             task's engine), joined back on the runs that integrate [0.2.0]
 ├ VISUALISE   --lowdim (umap,tsne by default): SCANPY_UMAP | RAPIDSSINGLECELL_UMAP and OPENTSNE_TSNE |
 │             CUML_TSNE per embedding task (by --umap_engine, --tsne_engine); SCANPY_PLOTEMBEDDING per unit
 │             and method, a figure per run and colour, and one comparison figure per colour [0.6.0]
 ├ EVALUATE    --scib, datasets with two or more batches or with labels: SCIBMETRICS_BENCHMARK per embedding
 │             task, against its dataset's baseline (a hidden reference; none with one batch); SCIBMETRICS_COLLECT
 │             per unit (table and figure, a row per run); ANNDATA_KNNAGREEMENT per unit with two or more runs
 ├ ASSEMBLE    per unit: ANNDATA_ASSEMBLE_EMBEDDINGS, the slim object (obs, every embedding, UMAP, t-SNE) with
 │             a CSV and JSON of its entries; the matrices the embeddings read (processed/, with a listing); per
 │             shared dataset, ANNDATA_ASSEMBLE_SHARED, its counts object with its runs' entries (a shared folder
 │             publishes no slim object); with --assemble, ANNDATA_ASSEMBLE, every other counts object with them too
 └ REPORT_HTML --report (on by default), once: report.html, every unit's figures and tables, and runs.csv [0.2.0]
main.nf        publish: and output {}: a folder per unit (<dataset>[/<part>][/<modality>],
               samples/<sample>[/<modality>]), index/ (datasets, runs, embeddings, processed, scib, knn_agreement,
               assembled), report.html and software_versions.yml
```

- `main.nf` is the pipeline and the workflow other pipelines include: its `params` block is the input (the
  samplesheet as a channel of `Row` records), its `publish:` section the output, one channel per entry. Help,
  `validateParameters()` and the parameter summary run only at launch. It plans the runs (`specs`, `baselines`)
  and every tool's arguments before any task starts; everything derived from the samplesheet is computed with
  channel operators.
- Every record carries what the steps after it need, so each subworkflow takes one channel (with values for its
  settings) and gathers a unit's items as soon as its own count has arrived: a slow sample holds up only the
  datasets it is in.
- Subworkflows: `subworkflows/local/{ingest,datasets,shared,from_embeddings,embed_gex,embed_atac,neighbors,`
  `visualise,evaluate,assemble}`.
- Joint multiome routes come later, as `embed_joint`.
- [Data flow](flow.md) follows the channels through each workflow on one example, with a glossary and one
  sample traced from its samplesheet rows to its published files.

## Records

`workflows/types.nf`, in pipeline order:

```groovy
record Row        { id; dataset?; gex?; atac?; metadata?; split_by? }   // one samplesheet row
record EmbeddingInput { dataset; modality; run; key; embeddings; adata; route?; dir?; params? }   // a sheet row
record Imported   { id; dataset; name; unit; modality; run; route; dir; key; embeddings; adata; params; n_rows;
                    n_runs }                                          // one embeddings-sheet row, resolved
record RunSpec    { run; route; modality; datasets; steps; params; tasks }   // one run, before it meets a dataset
record Member     { dataset; name; assay; sample; modality; source; metadata?; split_by?; position; dir?; shared? }
record Assay      { id; adata }                                      // one sample's ingested object
record Dataset    { id; name; unit; modality; samples; dir?; shared?; adata; n_obs; n_batches; nnz; summary }
record Run        { id; run; dataset; unit; modality; dir; route; steps; tasks; params; adata; nnz; n_batches; n_runs }
record Embedding  { id; run; dataset; unit; modality; dir; route; steps; task; key; embedding; summaries; processed?;
                    processed_task?; selected?; graph?; params; adata; nnz; n_batches; n_runs }
                                    // processed: the matrix it read, selected: its feature mask, graph: WNN's kNN graph
record Model      { id; dataset; dir; task; step; model }            // a trained generative model, once per task
record Neighbors  { id; run; dataset; unit; modality; dir; embedding_task; key; embedding; task; graph; summary;
                    params; adata; nnz; n_batches; n_runs }           // one run's kNN graph
record Lowdim     { id; run; method; dataset; unit; modality; dir; key; task; coords; summary; params; adata; nnz;
                    n_batches; n_runs }                               // one run's UMAP or t-SNE
record Plots      { id; dataset; method; dir; plots }                 // a unit's figures on one method
record Scores     { id; run; dataset; unit; dir; scores }             // one run's scib scores (its task's)
record ScoreTable { id; dataset; dir; table; figure }                 // a unit's scib table
record Master     { id; dataset; dir; embeddings?; table; listing; ...; obs_names }   // a unit's slim object, listings
record Arrays     { id; embedding_npy; connectivities_npz; distances_npz; umap_npy?; tsne_npy? }   // one run's files
record Assembled  { id; dataset; dir; assembled }                     // --assemble, and the shared objects
record DatasetRow, EmbeddingRow, ProcessedRow                        // index rows
record ProcessedListing { id; dir; table }                           // a unit's processed/processed.csv
```

| Item | id | Example |
|---|---|---|
| Row | `<sample>` | `S1` |
| Member, Assay | `<sample>.<modality>` (a member's `assay`) | `S1.gex` |
| Dataset | `<dataset>.<modality>`, where a split row gives `<dataset>.<value>.<modality>` and shared cells `<dataset>.shared.<modality>` | `atlas.gex`, `pbmc.D1.gex`, `atlas.shared.gex` |
| Run, Embedding, Neighbors, Umap, Scores | `<dataset id>.<run name>[-NN]` | `atlas.gex.pca_grid-01` |
| Task | `<dataset id>.<step>[-NN]` | `atlas.gex.pca-02` |
| unit; Plots, ScoreTable, Master | the dataset id, or `<dataset>.shared` for shared cells | `atlas.gex`, `atlas.shared` |
| Assembled | `<dataset id>` | `atlas.gex`, `atlas.shared.gex` |

`dir` is a dataset's output folder, relative to `--outdir`. `main.nf` works it out for each member from the whole
samplesheet (`membersOf`): the dataset's name, or `samples/<sample>` when other rows name datasets, then `/gex` or
`/atac` for a multiome dataset's own cells (none under `--multiome_mode shared`, which runs only the shared cells:
`dir` is null); DATASETS appends a split part's value. `shared` is the folder of the dataset's shared cells, or null.
Every record after it carries `dir`, so the output block places each file without looking anything up.

`unit` is what one folder gathers: a dataset's own id, or `<dataset>.shared` for the two datasets of shared cells.
ASSEMBLE, VISUALISE and EVALUATE `groupBy` the unit, with `n_runs` the runs of the unit (both modalities' for shared
cells), so a shared folder gets one listing, one figure set and one scib table. Run names are unique across
modalities, so the folder's files never collide.

A process declares only what it uses, and no module has a `meta` field (since 0.1.1). The workflow gives each
module a record of the fields its script or config reads, `nnz` included where `conf/modules.config` sizes memory by
it, and joins the output back to the full item by `id` (`item.join(output, by: 'id')`, then a map that keeps the
fields downstream needs).

- **Why not pass the item through:** every input is part of the task hash. Changing any field of it reruns the task
  on `-resume`, even a field the task never reads. Passing the cell-metadata path to ADATA_CONVERT, for example,
  would reconvert every 10x input whenever that CSV changed. The join keeps each task's cache keyed on what it
  actually uses.
- **Type checking:** a pass-through field typed `Record?` is not checked against a declared type when read back;
  the joined record keeps its fields' types.
- **The cost** is one join and one map around each process call. Nextflow 26.10.7 half-supports a pass-through
  (`.dev/meta_hash/extra.nf`): an input record may carry fields the process does not declare, and those are left out
  of the hash, but the process drops them from its output. Asked for a marker that passes a field such as `meta`
  through without hashing it ([nextflow-io/nextflow#8190](https://github.com/nextflow-io/nextflow/issues/8190),
  2026-12-09), Ben Sherman's answer was that a process should declare only what it uses: the modules followed it in
  0.1.1, and until then carried a `meta: Record?` with the task's engine and `nnz`.

## Module contract

Modules take one record and emit one, and declare only what they use. A GPU module is a module of its own:

```groovy
process RAPIDSSINGLECELL_PCA {
    tag id
    label 'process_medium'
    label 'process_gpu'
    accelerator 1
    container 'quay.io/cellgeni/rapids-singlecell:0.18.1'

    ext [ prefix: { output_prefix ?: id }, args: { rapidssinglecell_pca_args ?: '' } ]

    input:
    record(id: String, nnz: Long?, adata: Path, selected: Path?, rapidssinglecell_pca_args: String?,
           output_prefix: String?)

    output:
    record(id: id, embedding: file("${task.ext.prefix}.pca.h5ad"), summary: file("${task.ext.prefix}.pca.json"))

    topic:
    record(process: task.process, tool: …, version: eval(…)) >> 'versions'
    …
}
```

- **Summary JSON:** each step writes `<prefix>.<step>.json` with n_obs, dimensions, parameters, device, versions
  and runtime. nf-tests snapshot it without the runtime, because h5ad bytes are not stable.
- **Arguments:** the workflow builds each `<tool>_<step>_args` string from the run's params. `ext.args` is left for
  users, and `conf/modules.config` holds only resources.
- **Registry:** the 43 modules are published to the Nextflow registry's `cellgeni` namespace, each at 0.1.0, since
  release 0.5.0 (2026-12-19); the pipeline still includes its own copies from `modules/cellgeni/`.
- **Ported and reshaped from nf-metacells** (none of these was published):
  - `scanpy/normalizetotal` and `log1p` become `scanpy/log1pnorm`; `scanpy/hvg` and `scanpy/pca` stay. (Phase 1
    merged the three steps into `scanpy/preprocess`; phase 12 split them again, so the selection can come before or
    after the normalisation.)
  - `atac/tfidf` and `atac/lsi` stay two modules: the TF-IDF is the ATAC normalisation, which the spectral
    embedding reads too, and `atac/lsi` is the SVD of its input. (Phase 1 merged them; phase 12 split them again.)
  - `snapatac2/selectfeatures` and `spectral` stay two modules: the selection serves both ATAC routes.
  - `scanpy/neighbors` stays a step of its own (NEIGHBORS), with exact search; UMAP reads its graph.
  - Scripts read and write AnnData directly, without scio.py.

## Engine and GPU resources

- **`--engine cpu|gpu|auto`** (default `auto`), with per-tool `--<tool>_engine` overrides. A runs-sheet entry may
  set them too, for example to compare CPU and GPU.
- **`auto` resolves per tool to the measured winner.** GPU: neighbors/UMAP, t-SNE, scib, lsi, spectral (later scvi,
  resolvi). CPU: pca, regress, harmony, nmf, until measured otherwise. The normalisation and selection steps (log1pnorm, hvg, tfidf,
  accessible) have no GPU path.
- **One module per engine** (since 0.1.1): the GPU code of a step is a module of its own, named by tool
  (`rapidssinglecell/pca`, `rapidssinglecell/neighbors`, `rapidssinglecell/umap`, `cuml/tsne`, `cupy/lsi`,
  `cupy/spectral`), with
  the RAPIDS image and `accelerator 1`. The workflow resolves each task's engine (`resolveEngine`) and sends the
  task to the CPU or the GPU module of its step (`filter` on the engine, then `mix` of the two outputs). A step with
  no GPU module runs on CPU.
- **A tool that runs on both engines in one image** takes an explicit `engine` input: `scibmetrics/benchmark` sets
  `accelerator` from it and passes `--gpu` to its script.
- **`conf/base.config`** gives every task with an accelerator `--nv` (Singularity, Apptainer) or `--gpus all`
  (Docker). Until 0.1.1 the workflow put the engine in `meta.engine`, `conf/base.config` turned it into an
  accelerator, and one module per step branched on `task.accelerator`.
- **The `sanger` profile:**
  - LSF `-gpu "mode=shared:j_exclusive=yes:gmem=<tool gmem>:num=1"`, the `gpu` queue and `--nv`.
  - gmem grows on retry. Per-tool gmem: RAPIDS ≥ 40000 MB (keeps jobs off the V100s); scvi-tools about 10000 MB;
    scib 16000–20000 MB, with a matching `XLA_PYTHON_CLIENT_MEM_FRACTION`.
  - Profiles for the GPU-only clusters (cub22, tiger22, where every job needs `-gpu` and `-G <costcode>`) come
    later.

## Plots

Plots colour cells with scanpy's `color` argument (`sc.pl.embedding(basis='umap', color=…)`, or `basis='tsne'`),
so any obs column or gene can be used.

- **`--plot_color_by`** is a comma-separated list. It can name:
  - obs columns, from the input objects or from the metadata CSV attached at ingest (for example `sample`,
    `celltype`, `total_counts`, `pct_counts_mt`, doublet scores);
  - genes, for gex only. These are plotted as log-normalised expression, computed for just those genes from the
    counts object, normalised as `log1pnorm` does.
- **Default:** the batch key (when the dataset has two or more batches) and `--label_key`. A given
  `--plot_color_by` replaces this list rather than adding to it. nf-cluster appended to a default `leiden`, which was
  then always plotted.
- **Missing keys:** a key a dataset lacks is skipped with a warning, so one list serves datasets with different
  columns.
- **Other scanpy options** (`legend_loc`, `size`, `palette`, `ncols`, `vmax`) go through the plot module's
  `ext.args`.
- **Files:**
  - `<dataset>/plots/<method>/<colour>[.<page>].png` (`umap`, `tsne`): per colour, one panel per run of the folder,
    to compare routes and grid points side by side. Large grids are split across pages. A shared folder's figures
    take their colours from its gex object, for its atac runs too.
  - `<dataset>/plots/<method>/<colour>/<run>.png`: one figure per run and colour, a folder per colour (`cells`
    without colours).
  - `<dataset>/plots/spatial/<colour>.png`: the cells at their coordinates, drawn with the first method's figures.
  - All are rasterised PNGs at `--plot_dpi` (default 150).
- **Memory:** a plot task reads the slim embedding, the requested obs columns and the requested genes, never the
  whole object. nf-cluster's plot loaded the full h5ad into memory.

## Outputs and the nf-metacells handoff

```
results/
  software_versions.yml      nf-core's collated versions: process -> tool: version, then Workflow (pipeline, Nextflow)
  runs.csv                   run, route, datasets, steps, every resolved parameter
  index/
    datasets.csv     id, name, modality, samples, dir, n_obs, n_batches, adata, summary
    embeddings.csv   id, run, dataset, modality, route, dir, key, umap_key, tsne_key, embeddings, embedding_npy,
                     connectivities_npz, distances_npz, umap_npy, tsne_npy, adata, params
    processed.csv    id, dataset, dir, task, steps, h5ad
    scib.csv         id, dataset, dir, table, figure
  <dataset>[/<part>][/gex|atac]/, [samples/]<sample>[/gex|atac]/
    <dataset id>.h5ad              the counts object
    <dataset id>.embeddings.h5ad   obs and every run's embedding, UMAP and t-SNE (X_<run>, X_umap_<run>, X_tsne_<run>)
    obs_names.txt                  the row order of every .npy and .npz file
    embeddings/embeddings.csv, embeddings.json, runs/<run>.npy
    processed/processed.csv, tasks/<task>.h5ad   each matrix an embedding read (X only), named after its task
    neighbors/neighbors.csv, neighbors.json, connectivities/<run>.npz, distances/<run>.npz
    lowdim/umap.csv, umap.json, tsne.csv, tsne.json, umap/<run>.npy, tsne/<run>.npy
    plots/umap/, plots/tsne/: <colour>[.<page>].png, <colour>/<run>.png; plots/spatial/<colour>.png
    scib/runs/<run>.csv, scib/<dataset id>.scib.csv, .svg
    <dataset id>.assembled.h5ad    --assemble
  <dataset>/, [samples/]<sample>/  a multiome dataset's shared cells (--multiome_mode shared or all)
    <dataset>.shared.gex.h5ad, <dataset>.shared.atac.h5ad   the counts, with each modality's runs in obsm
    embeddings/, processed/, neighbors/, lowdim/, plots/, scib/<dataset>.shared.scib.csv   both modalities' runs
```

- **One row of `index/embeddings.csv` is what nf-metacells needs for one run:** a counts object (`adata`) and an
  embedding of the same cells (`key` in the slim object, `embeddings`).
  - A single-sample dataset gives a per-sample row: the case without integration.
  - A pooled dataset gives one row: one `.h5ad` and an integrated embedding, not split per sample.
- **nf-metacells follow-up** (its own plan and release):
  - It drops REPRESENT_RNA/ATAC, its nine representation modules and the raw I/O mode.
  - Its samplesheet gains the same `dataset` column plus `embedding` and `embedding_key`.
  - It can read `embeddings.csv`, filtered to one run, directly.

## Repository layout

nf-core template shape, typed:

```
main.nf                   params {}, entry workflow (includable), output {} block
workflows/routes.nf; workflows/types.nf
subworkflows/local/…      ingest, datasets, from_embeddings, embed_gex, embed_atac, visualise, evaluate, assemble
modules/cellgeni/<tool>/<subtool>/   main.nf, meta.yml, README.md, resources/usr/bin, tests/ (snapshots)
conf/base.config          labels process_single|low|medium|high|long|high_memory|gpu; --nv for GPU tasks
conf/modules.config       resources only; conf/sanger.config (profile); conf/test*.config
assets/schema_input.json, assets/schema_runs.json, assets/schema_embeddings.json, nextflow_schema.json (flat params)
docker/<image>/           Wave specs (CPU, pip) and Dockerfiles with lock files (CUDA)
docs/                     the documentation site (Jekyll, Just the Docs); CITATIONS.md, CHANGELOG.md, README.md, AGENTS.md
tests/                    synthetic test data and its generator, Python tests of the module scripts; .github/workflows/ci.yml
```

There is no `lib/`: the planning helpers (`runSpecs`, `baselineSpecs`, `baselineRuns`, `resolveEngine`,
`matchesAny` and the rest) are Nextflow functions in `workflows/routes.nf`, included by name. Nextflow puts only the
launched project's `lib/` on the classpath, so a pipeline that includes `main.nf` would not find our classes: with
`matchesAny` moved to a `lib/` class, an including script failed to compile ("`Helpers` is not defined") unless it
passed `-lib` pointing at our folder (`.dev/p16-lib`, 2026-12-18). Nextflow's strict-syntax guide also keeps helper
functions in scripts and leaves `lib/` to custom types and to Groovy code waiting to be ported, and a `lib/` class
is plain Groovy: it cannot use the record types of `workflows/types.nf`, and the type checker does not check it.

## Containers

Every image is pinned. CUDA builds are CUDA 12 only, because the farm runs driver 550.

| Image | Used by | Status |
|---|---|---|
| scanpy (+ scikit-learn, scikit-misc, matplotlib) | log1pnorm, hvg, tfidf; CPU pca, regress, nmf, umap, plots, kNN agreement, report | Wave, nf-metacells' spec |
| harmonypy 2.1.0 | CPU harmony | Wave (conda only), since 0.2.0 |
| rapids-singlecell 0.18.1 | GPU pca, regress, harmony, neighbors/umap, t-SNE (cuML); CuPy LSI, NMF and spectral | `quay.io/cellgeni`, exists |
| openTSNE 1.0.4 | CPU t-SNE | Wave (conda only), since 0.6.0 |
| snapatac2 2.10.0 | accessible (select_features), spectral on CPU | Wave, exists |
| adata-cli 0.18.1 (pinned by version) | convert, attachobs, concat, split | `quay.io/cellgeni`, exists |
| scvi-tools | scvi, resolvi (later scanvi, peakvi, multivi) | `quay.io/cellgeni/scvi:1.3.2` exists; rebuilding on 1.5.x is still to be decided |
| scib-metrics 0.6.3 (jax 0.7.1, CUDA 12) | evaluate | `community.wave.seqera.io/library/python_pip_scib-metrics_jaxcuda12_pruned:76f04a4c8c409e92`, a Wave build of `docker/scib-metrics/environment.yml` (the CUDA libraries come with the `jax[cuda12]` wheels). The existing 0.5.7 stays for tic-4101 only |

### Why scib-metrics 0.6.x and not the existing 0.5.7 image

Decided on 2026-12-08 from the changelog for 0.5.8 to 0.6.3.

- **Two default metrics now match their reference definitions:**
  - iLISI and cLISI (0.6.0, #266): the kNN neighbour count matches harmonypy, because the cell itself is removed
    from a precomputed kNN.
  - Graph connectivity (0.6.3, #312): components are found on the symmetric UMAP connectivities, as in the
    original scib, instead of the directed kNN graph. Scores may rise.

  0.5.7 deviates on both, and a new pipeline should not build that in.
- **Silent wrong results now fail** (0.6.1, #287): kBET on single-batch input used to return 0, and now raises.
  silhouette_batch, BRAS and PCR also raise on degenerate input. Datasets with one batch never reach scib here, so
  these errors only catch bugs.
- **Other gains:**
  - Seeded Leiden (0.5.8, #240).
  - kBET reworked for newer numpy (0.5.9).
  - pandas 3 and anndata 0.13 fixes (0.5.10, 0.6.2), and umap-learn 0.6 support (0.6.3, #310).
  - `plot_results_table(ax=…)` (0.6.3, #319), so the results table can be a panel of a larger figure.
  - The new sBEE metric (0.6.0).
- **Unchanged:** nothing in the changelog touches JAX, GPU, memory, speed or nearest-neighbour backends. The
  tic-4101 GPU findings still hold, including running pcr_comparison as a separate pass.
- **Cost:** low. The 0.5.7 image already runs Python 3.13 and numba 0.61, which meets 0.6.x's floors (Python ≥
  3.12, numba ≥ 0.59).
- **The new image:**
  - Keeps jax and jaxlib 0.7.1 with the CUDA 12 plugin, which ran scib on the farm22 `gpu` queue in tic-4101.
  - Moves to the shared stack: Python 3.12, anndata 0.13.4, scanpy 1.12.6, pandas < 3 (0.5.7 has anndata 0.12.2
    and scanpy 1.11.4).
  - Is a Seqera Containers (Wave) build pinned by tag: the `jax[cuda12]` pip wheels carry the CUDA libraries, so it
    needs no CUDA base image, Dockerfile or quay robot. `latest` is never used.
- **Comparability:** scores from 0.5.7 and 0.6.x must not be mixed, because LISI and graph connectivity moved.
  tic-4101 should pin `0.5.7` explicitly: its config points at `latest` (`conf/sanger.config:20-21`).

## Code to reuse

- **nf-metacells** (`/lustre/scratch124/cellgen/cellgeni/aljes/nf-metacells`):
  - The typed `adata/convert` and `adata/attachobs` modules.
  - The step scripts in `modules/cellgeni/{scanpy,atac,snapatac2}/*/resources/usr/bin/`, for their logic only.
  - The GPU block in `conf/base.config`, and `docker/`.
  - `tests/data/make_test_data.py`, and the GPU smoke and parity scripts in `tests/gpu/`.
- **nf-cluster** (`/lustre/scratch124/cellgen/cellgeni/aljes/nf-cluster`; the checkout's commit matches GitHub
  `main` at 227ced9):
  - The rapids-singlecell neighbors and umap scripts, with their slim-AnnData trick.
  - `embeddingplot.py`.
  - The matrix-free CuPy spectral port.
  - The untracked out-of-core GPU spectral (`scripts/spectral.py`): check with its author before relying on it.
  - The cluster-informed feature selection, for a later iterative-spectral route.
- **tic-4101** (`/lustre/scratch127/cellgen/cellgeni/tickets/tic-4101/integration_aug26/integration/052_hvg_scvi_scib_pipeline`):
  - Batch-aware HVG ranking.
  - scVI training (`bin/integrate.py`).
  - Stratified downsampling (`preprocess_downsample.py`).
  - GPU scib with a separate pcr pass (`bin/benchmark.py`), and the results table (`bin/plot_scib.py`).
  - LSF GPU options per cluster (`conf/sanger.config`).
  - The write-ups `run/experiments/SCIB-GPU.md` and `EXPERIMENTS.md`.
- **tic-3970** (`/lustre/scratch127/cellgen/cellgeni/tickets/tic-3970/nf-resolvi/bin`):
  - `integrate_resolvi.py`.
  - `visualize.py` (rapids-singlecell UMAP and plots).
  - The grid fan-out pattern.
- **Registry:** `cellgeni/anndata/concat` and `cellgeni/anndata/concatondisk`.

## Testing

How to run the tests: [Testing](testing.md). The design:

- **Synthetic test data:** gex, atac, paired multiome, a multi-sample object (for `split_by`), and spatial
  coordinates over two slices. The data files are in iRODS, one version per regeneration, never changed; the sheets
  are in git.
- **Module nf-tests** snapshot each step's summary JSON. The modules with a GPU path also have a GPU test, which
  checks that the summary says `gpu` and that its engine-independent fields match the CPU snapshot.
- **Pipeline nf-tests:** one per test profile. Each snapshots the published files and every dataset's folder and
  cells, and runs the output checker (`tests/scripts/check_outputs.py`), which also checks real runs' results.
  `test_multiome` also runs with `--engine gpu`.
- **Where they run:** the nf-tests and the Python tests run on the Sanger farm, as LSF jobs (`tests/scripts/`);
  GitHub runs lint and the CPU Python tests.
- **Real data:** each phase ends with a resumed run on REQ-85978, checked with the output checker. GPU outputs are
  compared by structure (variance ratios, kNN overlap, scib deltas), not exact values.
- **scib image check:** before phase 2 relied on the new image, one known dataset was scored with both 0.5.7 and
  0.6.x, so the results can be related to tic-4101's.
- **Phase 1 parity:** on nf-metacells' test data, `gex:pca`, `atac:lsi` and `atac:spectral` matched the embeddings
  nf-metacells computes itself.

## Roadmap

Phases 0–2 built the pipeline; the pipeline review (2026-12-16) then reworked it in phases 0–15 of its own plan
(`.dev/review/fix-plan.md`). From here on, phases are numbered after those, so "phase N" means one branch's work
whichever plan it came from.

| Phase | Scope | Done when | State |
|---|---|---|---|
| 0 Scaffold and spikes | Repository, CI, labels, `sanger` profile, schemas, test data, ported ingest. Spikes: runs-sheet parsing (nf-schema on YAML lists, or a params file), `meta.engine` read in config closures, adata concat/split at scale | Lint clean, stub run green, spike notes written | done (2026-12-08) |
| 1 Serve nf-metacells | Datasets (`dataset` column, concat, `split_by`); runs (params, grids, dataset filters, step keys); `gex:pca`, `atac:lsi`, `atac:spectral`; slim outputs; index CSVs; engine plumbing | Parity with nf-metacells on its test data; first release | done: CPU and GPU give the same embeddings on REQ-85978; released as 0.1.0 (2026-12-18) |
| 2 Look and score | VISUALISE (UMAP; PNGs coloured by `--plot_color_by` obs columns and genes; comparison figures per dataset); EVALUATE (scib-metrics 0.6.x image, GPU by default, subsample, per-metric results) | scib table and plots on test data and on one real dataset | done (2026-12-09): REQ-85978's 20 datasets, on CPU and on GPU |

What comes after release 0.1.0 is planned release by release in [Roadmap](roadmap.md), with the methods no release
holds yet under [Not scheduled](roadmap.md#not-scheduled).
