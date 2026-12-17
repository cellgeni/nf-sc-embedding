# Changelog

Pipeline versions are calendar versions (`YY-DDD`); modules have their own semver.

## Unreleased

First version: the routes nf-metacells computed itself, and the infrastructure every later route builds on
(docs/architecture.md, phases 0–2).

### Added
- **Datasets:** samplesheet with `id, dataset, rna, atac, metadata, split_by`.
  - Rows that share `dataset` are pooled (adata-cli concat), and a sample may be in several datasets.
  - `split_by` cuts one object into one dataset per value of an obs column.
  - `examples/` holds an example of every input file (samplesheet, runs sheet, cell metadata), explained in its
    README.
- **Ingest:** once per sample, with adata-cli 0.18. 10x `.h5`/mtx inputs are converted, cell metadata (the
  samplesheet's `metadata` column) attached and barcodes made unique (`--barcode_delimiter`, which keeps the original
  names in obs `original_obs_names`, or the column `--original_names_key` names: objects often have a `barcode`
  column already). RNA features are named by gene id, with the symbols in `var['gene_symbols']`.
- **Routes:**
  - `rna:pca`: normalise → log1p → highly variable genes → PCA, with scanpy or rapids-singlecell. A gene without
    counts is never selected (rapids-singlecell 0.18's cut-off let them through), and the GPU PCA leaves out any it is
    given (rapids-singlecell refuses them);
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
- **Figures:** a UMAP of every run, with figures coloured by obs columns and genes (`--plot_color_by`, scanpy's
  `color`; a gene by id or symbol), per run and side by side (framed panels, with the legend on the last one).
- **Scores:** scib-metrics 0.6.3 for datasets with two or more batches (`--scib`), with the cell labels of
  `--label_key` (default `celltype`), on a stratified subsample (`--scib_fraction`). Only the cells with a label are
  scored; when no cell has one, every cell gets the label-free metrics (iLISI, kBET over all cells, PCR comparison),
  and the table has no Total. PCR comparison scores against an unintegrated baseline, which `--scib` adds as a run
  of its own: `pca_baseline` (`rna:pca`) and `lsi_baseline` (`atac:lsi`), with the pipeline's parameters, sharing the
  tasks of a run that has the same ones. Each embedding is scored once, for every run that shares it. Outputs are a
  table with a row per run and scib-metrics' results figure, both unscaled.
- **Outputs:** every dataset's object as `<dataset>/<dataset>.h5ad` (an input used as it is too), slim embedding
  objects (cell names and obsm), step summaries, `embeddings.csv` (each run's embedding and counts object, for
  nf-metacells), and one object per dataset with every run's embedding and UMAP (`--assemble`, on by default; an
  obsm entry the dataset already has under the same name is replaced, with a warning). A dataset is built as soon as
  its own samples are ingested, and its figures, scores table and assembled object are made as soon as its own runs
  are done, whatever the other datasets' progress.
- **Includable:** other pipelines include `main.nf` as a workflow. They pass the samplesheet as a channel of `Row`
  records with the settings, and get every output back as a channel of typed records.
- **Resources:** steps that load a count matrix ask for memory by the values it stores, counted without loading it
  (`nnz` in each dataset's summary): 58 GB for LSI of 1.35e9 values, which peaked at 37 GB, where a request by file
  size asked for 178 GB. Module caches go to a per-user `/tmp` directory when the job has no `TMPDIR`.
- **Modules:** 15 typed modules under `modules/cellgeni/` following the nf-core typed-records proposal, with nf-tests.
