# Changelog

Pipeline versions are calendar versions (`YY-DDD`); modules have their own semver.

## Unreleased

First version: the routes nf-metacells computed itself, and the infrastructure every later route builds on
(docs/developers/architecture.md, phases 0–2).

### Added
- **Datasets:** samplesheet with `id, dataset, gex, atac, metadata, split_by`.
  - Rows that share `dataset` are pooled (adata-cli concat), and a sample may be in several datasets.
  - `split_by` cuts one object into one dataset per value of an obs column.
  - `examples/` holds an example of every input file (samplesheet, runs sheet, cell metadata), explained in its
    README.
- **Ingest:** once per sample, with adata-cli 0.18. 10x `.h5`/mtx inputs are converted, cell metadata (the
  samplesheet's `metadata` column) attached and barcodes made unique (`--barcode_delimiter`, which keeps the original
  names in obs `original_obs_names`, or the column `--original_names_key` names: objects often have a `barcode`
  column already). RNA features are named by gene id, with the symbols in `var['gene_symbols']`.
- **Routes:**
  - `gex:pca`: normalise → log1p → highly variable genes → PCA, with scanpy or rapids-singlecell. Genes without
    counts are left out before the selection, as scanpy's `recipe_zheng17` does: `cell_ranger`'s percentile bins
    failed when more than 10% of the genes had none (PBMC10K), and rapids-singlecell 0.18's cut-off let them through.
    The GPU PCA leaves out any gene without values it is given (rapids-singlecell refuses them);
  - `atac:lsi`: feature selection → TF-IDF → SVD, with SciPy or CuPy. TF-IDF divides by the cell's counts over
    every feature, as in Signac, and the SVD is of the selected features. TF-IDF scales the counts in place, with no
    copy of the matrix (muon's diagonal products failed on the GPU at 1.35e9 non-zeros). On CPU, ARPACK's sparse
    products use every thread (same result, 2.5–3.5x faster on 8 CPUs); the SVD is seeded by `--seed`;
  - `atac:spectral`: feature selection → spectral, with snapATAC2 or a CuPy port of its cosine algorithm
    (with its feature weights, log(n / df)). Both engines embed cells similar to no other cell at the origin, and the
    step summary counts them (`n_isolated`). snapATAC2 alone gives each cell without counts in the selected features
    an eigenvalue-1 component of its own (6 of 27 components on a 115,503-cell object, which inflated scib's PCR
    comparison), and fails on a cell whose features no other cell has. A run that keeps no component fails;
  - the two ATAC routes share their feature selection (snapATAC2): the 100,000 most accessible features after
    leaving out the 0.5% most and least accessible. snapATAC2's own default, 500,000, is sized for tile matrices
    and keeps nearly every peak of a peak matrix.
- **Runs:**
  - a runs sheet (`--runs`, YAML/JSON, required) with hyperparameter grids and dataset filters. It and the
    samplesheet must agree, or the run stops before any task with every problem listed: a route with no data, data
    with no route, a `datasets:` pattern that matches no dataset of its route's modality (a split dataset's parts are
    `<name>.<value>`), a sample listed with different files, or `split_by` on a dataset of several rows;
  - defaults: 5,000 highly variable genes, 100,000 ATAC features, 50 components for PCA, LSI and spectral, and
    seed 4;
  - steps shared between runs run once;
  - `runs.csv` maps run names to parameters.
- **Engine:** `--engine cpu|gpu|auto` and per-tool engines; Sanger GPU requests in `-profile sanger`.
- **kNN graphs:** every embedding task gets an exact kNN graph (scanpy with scikit-learn's search, or
  rapids-singlecell's `brute`; `--neighbors_n_neighbors`, default 15, Euclidean; `--neighbors_engine`, `auto` = GPU),
  with or without `--umap`. Runs that share an embedding share its graph. It is published as two scipy sparse
  matrices, `neighbors/<run>.connectivities.npz` and `.distances.npz`, for clustering. Exact search because on
  PBMC10K scanpy's default, pynndescent, kept only 94% of the exact neighbours (cellgeni/rapids-comparison).
- **Figures:** a UMAP of every run (`--umap`, on by default), drawn from its kNN graph, with figures coloured by obs
  columns and genes (`--plot_color_by`, scanpy's `color`; a gene by id or symbol), per run and side by side (framed
  panels, with the legend on the last one).
- **Scores:** scib-metrics 0.6.3 for datasets with two or more batches (`--scib`), with the cell labels of
  `--label_key` (default `celltype`), on a stratified subsample (`--scib_fraction`). Only the cells with a label are
  scored; when no cell has one, every cell gets the label-free metrics (iLISI, kBET over all cells, PCR comparison),
  and the table has no Total. PCR comparison scores against an unintegrated baseline, `gex:pca` or `atac:lsi` with
  the pipeline's parameters: a hidden reference, computed only for the datasets scib scores and never listed as a
  run, that shares the tasks of a run with the same parameters. Its names, `pca_baseline` and `lsi_baseline`, are
  reserved. Each embedding is scored once, for every run that shares it. Outputs are a table with a row per run and
  scib-metrics' results figure, both unscaled.
- **Outputs** (docs/reference/outputs.md):
  - a folder per dataset: `gex/` and `atac/` first when the samplesheet has both, then each named dataset (a split
    one has a folder per part), then the samples, under `samples/` when named datasets exist;
  - in each: the dataset's counts object (an input used as it is too) and one slim object,
    `<dataset>.embeddings.h5ad`, with the cell names, obs and every run's embedding (`X_<run>`) and UMAP
    (`X_umap_<run>`), and no count matrix;
  - a listing per kind of entry, a CSV and a JSON: `embeddings/embeddings.csv` (each run's route, the task that
    computed it, which runs that share an embedding have in common, and every parameter of the run),
    `neighbors/neighbors.csv` and `umap/umap.csv` (each run's embedding, task and parameters); the JSON adds every
    step's summary, in route order;
  - every run's embedding and UMAP is also a numpy file, `embeddings/<run>.npy` and `umap/<run>.npy`, and its kNN
    graph two npz files, with rows in the order of `embeddings/obs_names.txt`, so one run loads without the others;
  - `index/` holds `datasets.csv`, `runs.csv` (run names to parameters), `embeddings.csv` (each run's obsm key, its
    numpy and npz files and counts object, for nf-metacells) and `scib.csv`;
  - `software_versions.yml`, nf-core's collated versions file, gives every tool's version and the pipeline's;
    Nextflow's reports are no longer written (`-with-trace` and the others still give them);
  - `--assemble` (off by default) adds the counts object with every embedding and UMAP, `<dataset>.assembled.h5ad`
    (an obsm entry the dataset already has under the same name is replaced, with a warning);
  - a dataset is built as soon as its own samples are ingested, and its figures, scores table and objects are made
    as soon as its own runs are done, whatever the other datasets' progress.
- **Starting from embeddings:** `--embeddings <sheet>`, in place of `--input` and `--runs`, takes existing
  embeddings (obsm entries of `.h5ad` files or `.zarr` stores) with their datasets' counts objects, and makes the
  UMAPs, figures, scib scores (against a baseline computed from the counts objects) and slim objects as a full run
  does. A previous run's `index/embeddings.csv` works as it is. The rows are checked together before any task, an
  embedding must hold every cell of its counts object, and the counts objects are not copied. Test profile
  `test_embeddings`.
- **Includable:** other pipelines include `main.nf` as a workflow. They pass the samplesheet as a channel of `Row`
  records with the settings, and get every output back as a channel of typed records.
- **Resources:** steps that load a count matrix ask for memory by the values it stores, counted without loading it
  (`nnz` in each dataset's summary): 58 GB for LSI of 1.35e9 values, which peaked at 37 GB, where a request by file
  size asked for 178 GB. Module caches go to a per-user `/tmp` directory when the job has no `TMPDIR`.
- **Documentation site** (`docs/`, Jekyll with Just the Docs, for GitHub Pages): a quickstart, getting started, how
  it works, ten guides, method pages sorted by step, modality and flavour (with the planned methods' principles), a
  reference of every parameter, sheet column, route and output file, troubleshooting, and developer pages. The
  method pages show each route's UMAP on PBMC10K (10x's 10k PBMC multiome), from the run in `docs/_scripts/pbmc10k/`.
  It replaces `docs/usage.md` and `docs/output.md`; the README is now a short introduction.
- **Modules:** 16 typed modules under `modules/cellgeni/` following the nf-core typed-records proposal, with nf-tests.
  Their versions stay at 0.x until they are stable: a breaking change bumps the minor version (0.1.2 to 0.2.0),
  anything else the patch; none is published yet. ANNDATA_ASSEMBLE 0.1.2 adds a slim mode (`--slim`: obs and obsm only), writes a table and a JSON list of its
  entries with their step summaries, takes the obsm key to read from each object (`keys`), reads only that entry and
  the cell names, and writes each entry as a numpy file (`--arrays`). 0.2.0 adds extra columns per entry (`fields`),
  a listing per group of entries (`groups`), several step summaries per entry (`summary_names`), and kNN graphs
  (key `obsp`), aligned by cell name and written as npz files. SCANPY_NEIGHBORS 0.2.0 (nf-metacells' 1.0.0 on typed
  records, exact search on both engines) is new, and SCANPY_UMAP 0.2.0 draws a UMAP from a given graph.

### Changed since the first builds on `dev` (breaks pipelines that include `main.nf`, such as nf-metacells)
- RNA is `gex` everywhere: the samplesheet column, the routes (`gex:pca`), dataset ids (`S1.gex`), output folders
  and `--gex_counts_key`.
- The output layout above replaces the flat `<dataset id>/` folders, per-run `.h5ad` files and top-level index
  files; `embeddings.csv` points at the slim object and its obsm key instead of a file per run.
- The scib baseline is no longer a run: it has no rows in `runs.csv`, `embeddings.csv`, the figures or the scib
  tables.
- `--assemble` is off by default.
- `--plot` is `--umap`: one flag computes the UMAPs and draws their figures.
- The kNN graph is a step of its own: `--umap_n_neighbors` is `--neighbors_n_neighbors`.
- `embeddings/embeddings.csv` lists only the embeddings, with route, task and parameter columns in place of `step`;
  the UMAPs are listed in `umap/umap.csv`. Its JSON gives each entry's step summaries as `steps` (a list) in place of
  `summary`.
- `--input` and `--runs` are no longer required on their own: a launch gives both, or `--embeddings`.
- The samplesheet is checked against `assets/schema_input.json` again (since the samplesheet became a channel of
  records, it was not, so a sample id with a `.` passed).
