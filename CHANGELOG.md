# Changelog

Pipeline releases and modules each have their own semantic versions, at 0.x for now: a breaking change bumps the
minor version, anything else the patch.

## Unreleased

### Added
- **t-SNE** of every run, next to its UMAP, once per embedding task: openTSNE 1.0.4 on CPU (`OPENTSNE_TSNE`, a new
  conda-only image, `docker/opentsne/environment.yml`) or cuML on GPU (`CUML_TSNE`, in the rapids-singlecell image),
  engine `--tsne_engine` (`auto`: GPU). Both engines follow openTSNE's defaults: 3 × perplexity neighbours
  (`--tsne_perplexity`, 30), a PCA start, 250 iterations at early exaggeration 12, then 500. Each run's t-SNE is
  `lowdim/tsne/<run>.npy` and obsm `X_tsne_<run>`, listed in `lowdim/tsne.csv` and `.json`, with figures in
  `plots/tsne/` and a "t-SNEs" section in the report; `index/embeddings.csv` has `tsne_key` and `tsne_npy` columns.
- Modules `opentsne/tsne` and `cuml/tsne`, at 0.1.0.
- **biVI** (`gex:bivi`): an embedding of each gene's unspliced and spliced counts by biVI (Carilli et al. 2024), scVI
  with a likelihood from a model of transcription, splicing and degradation: `bivi_mode` `bursty` (the default),
  `extrinsic` or `constitutive`. Default steps `log1pnorm` → `hvg` → `bivi`, sharing `gex:pca`'s tasks; it models the
  batch (`bivi_batch_key`, default `--batch_key`) and trains on the GPU by default (`bivi_engine`), its model
  published like scVI's. Hyperparameters `bivi_n_latent` (10), `bivi_n_hidden` (128), `bivi_n_layers` (3),
  `bivi_dropout_rate` (0.1), `bivi_max_epochs` (scvi-tools' heuristic), `bivi_batch_size` (128) and `bivi_lr`
  (0.001), with the KL term warmed up over half the epochs and the seed `--seed`. Training skips each step whose
  gradients are not all finite, leaving the weights as they were, and the summary counts them (`skipped_steps`): the
  bursty likelihood's gradient is infinite in float32 when a gene's unspliced mean falls below about 10⁻¹³, which made
  PBMC10K's training NaN at epoch 213 without it. New module `bivi` (`BIVI`), at
  0.1.1, and image `quay.io/cellgeni/bivi:0.1.1`: the bivi package 0.1.1
  ([cellgeni/biVI](https://github.com/cellgeni/biVI), biVI's code from pachterlab/CGCCP_2023 at commit 8e4b6c9,
  packaged with the authors' agreement), on the scvi-tools image. Method page: Methods › Embedding › biVI, with PBMC10K and the PBMC pair (their Velocyto counts
  from STARsolo, `docs/_scripts/bivi/`).
- **`--spliced_key` and `--unspliced_key`** (defaults `layers/spliced`, `layers/unspliced`): where each gene's
  spliced and unspliced counts are, `X` or a layer, several joined by commas summed
  (`layers/unspliced,layers/ambiguous`). A dataset that a `gex:bivi` run applies to without them stops the launch,
  which names the runs and the matrices the dataset has.
- **ANNDATA_INSPECT lists each object's matrices** (`X`, `raw/X`, `layers/<name>`) as the dataset's `elements`;
  module `anndata/inspect` 0.1.1.
- **Test profile `test_splicing`:** synthetic spliced, unspliced and ambiguous counts (`velocyto.h5ad`,
  `velocyto_s2.h5ad`, from `tests/data/make_test_data.py`), with scVI and biVI's three modes.

### Changed
- **`--lowdim` replaces `--umap`** (breaking): a comma-separated list of the low-dimensional visualisations to
  compute and draw, `umap,tsne` by default, or `none` (was `--umap false`). `--umap` is refused at launch.
- **The UMAPs move to `lowdim/`** (breaking): `lowdim/umap/<run>.npy` (was `umap/runs/<run>.npy`), listed in
  `lowdim/umap.csv` and `.json` (was `umap/umap.csv`), next to the t-SNEs.
- **Figures go in a folder per method** (breaking): `plots/umap/<colour>[.<page>].png` and
  `plots/umap/<colour>/<run>.png` (were `plots/<colour>...`), and the same in `plots/tsne/`; uncoloured figures are
  named `cells` (were `umap`), as the figures on the coordinates are. `plots/spatial/` stays.
- `scanpy/plotembedding` 0.2.0 (breaking): it takes `coords` (slim objects with `obsm['X_<basis>']`) and `basis`
  (`umap` or `tsne`) in place of `umaps`, and writes into `plots/<basis>/`. `report/html` 0.2.0 (breaking): the
  figure kinds are `umap_figure` and `tsne_figure` (was `figure`).
- **Harmony only after embeddings that do not model batches** (breaking): `integrate: harmony` is refused at launch
  on `gex:scvi`, `gex:scanvi`, `gex:resolvi`, `gex:scviva` and `atac:peakvi`, which correct for batches themselves
  through their batch key, so Harmony would correct them twice. It stays on `gex:pca`, `gex:banksy`, `atac:lsi` and
  `atac:spectral`.
- **README and docs home:** a diagram of the routes and their steps, with batch correction marked before, inside
  or after the embedding (`docs/assets/pipeline.svg`, drawn by `docs/_scripts/diagram/pipeline.py`), and a README
  that covers 0.5.0: every route with its default steps, batch correction, the report, the models, the registry.
- **Docs:** the site is built from the `dev` branch, so it shows a change as soon as it is merged, before a release
  has it.

### Fixed
- **The ATAC peak selection is the same on every host:** snapATAC2 2.10 ranks peaks with NumPy's default sort, which
  orders equal totals differently on AMD and Intel CPUs, so peaks tied at a cut-off changed with the node (up to 26
  of 100,000 selected peaks swapped on a real dataset). `snapatac2/selectfeatures` 0.1.1 ranks tied peaks by their
  position, later first (scverse/SnapATAC2#531).

## 0.5.0 (2026-12-19)

Classic batch integration, the HTML report and scores for datasets with one batch (0.2.0 on the roadmap),
classic modality integration (0.3.0), the deep generative models (0.4.0) and spatial embeddings (0.5.0), released
together, with two pieces of 0.6.0: the scaling step and the Pearson residuals and PFlog normalisations. Versions
0.2.0 to 0.4.0 were never released. The modules are published to the Nextflow registry, each at 0.1.0.

### Added
- **Harmony** (`integrate: harmony` in a runs-sheet entry, on any route): corrects the run's embedding for the obs
  column `--harmony_batch_key` (default `--batch_key`), with harmonypy 2.1 on CPU (`HARMONYPY_HARMONY`) or
  rapids-singlecell on GPU (`RAPIDSSINGLECELL_HARMONY`), engine `--harmony_engine`. `integrate: [none, harmony]`
  makes a plain and a corrected run that share the embedding task. Runs that integrate leave out datasets with one
  batch, with a warning, and a dataset left with no run is not published. New parameters `--harmony_theta` (2.0) and `--harmony_max_iter` (10).
- **Residual regression** (`regress: <obs columns>` in a `gex:pca` entry): regresses the columns out of each
  selected gene before the PCA, with scanpy (`SCANPY_REGRESSOUT`) or rapids-singlecell
  (`RAPIDSSINGLECELL_REGRESSOUT`), engine `--regress_engine`. `total_counts` and `n_genes_by_counts` are computed
  from the counts when the obs lacks them.
- **Run names** without a `name` get `_regress` and `_harmony` when every run of the entry regresses or integrates
  (`pca_regress`, `lsi_harmony`).
- **`report.html`** (`--report`, on by default): one self-contained page with every folder's comparison figures,
  scib table and figure, kNN agreement, and the runs table (`REPORT_HTML`).
- **kNN agreement** (with `--scib`): each folder with two or more runs gets `scib/<folder>.knn_agreement.csv` and
  `.svg`, the mean fraction of each cell's neighbours that two runs' graphs share, for every pair of runs, listed in
  `index/knn_agreement.csv` (`ANNDATA_KNNAGREEMENT`). It needs neither labels nor batches.
- `index/datasets.csv` has an `n_labels` column, and `inspect.json` an `n_labels` field: the distinct
  `--label_key` values among the labelled cells.
- The harmonypy image (`docker/harmonypy/environment.yml`, conda only) and modules `harmonypy/harmony`,
  `rapidssinglecell/harmony`, `scanpy/regressout`, `rapidssinglecell/regressout`, `anndata/knnagreement` and
  `report/html`, at 0.1.0. `anndata/inspect` counts labels and `scibmetrics/benchmark` scores one batch; both stay
  at 0.1.0, since no module is published yet.
- Test profile `test_integrate`: Harmony on PCA and LSI and a regression, on the multiome samplesheet.
- **Docs:** the Harmony and residual regression pages show the PBMC pair, PBMC10K pooled with 10x Genomics' sorted
  PBMC 10k and labelled by CellTypist (`docs/_scripts/pbmc_pair/`), on both engines. The REQ-85978 example runs
  Harmony on the pooled samples and a depth regression.
- **Multiome routes** embed a multiome dataset's two modalities together, on its shared cells, from a gex run and an
  atac run of the runs sheet, which the entry names (`gex_run`, `atac_run`, both required):
  - `multiome:wnn`: weighted nearest neighbours of the two runs' embeddings, each scaled to unit length per cell, with
    muon (`MUON_WNN`). Its graph is the run's kNN graph (`--neighbors_n_neighbors` neighbours), and its embedding the
    graph's spectral embedding (`--wnn_n_comps`, 30).
  - `multiome:mofa`: MOFA+ factors of the matrices the two runs' embeddings read, with mofapy2 (`MOFAPY2_MOFA`,
    `--mofa_n_factors`, 10). It holds both matrices dense.
  - `multiome:spectral`: snapATAC2's joint spectral embedding of the two modalities' counts, in the two runs'
    features (`SNAPATAC2_MULTISPECTRAL`, `--multispectral_n_comps` 30, `--multispectral_weighted_by_sd` true); its
    runs are named `multispectral` by default.

  A multiome run belongs to its shared folder: its embedding is in both objects, its rows name the gex dataset
  (`<name>.shared.gex.<run>`), and scib scores it with the folder's other runs, against the gex baseline. From an
  embeddings sheet, a `multiome:*` row gets a kNN graph of its embedding. The launch stops on a multiome entry whose
  inputs are missing or of the wrong modality, or that sets chain keys, and on a multiome route without shared cells.
- The muon image (`docker/muon/environment.yml`, conda only: muon, mudata, mofapy2) and modules `muon/wnn`,
  `mofapy2/mofa` and `snapatac2/multispectral`, at 0.1.0.
- Test profile `test_multiome` runs the three multiome routes on every shared-cell folder.
- **Docs:** a Modality integration step in Methods, with WNN, MOFA+ and joint spectral pages and their PBMC10K
  figures.
- **Generative models** (scvi-tools 1.5.3), trained on the GPU by default (`auto`) or on the CPU, each reading the
  counts (checked to be whole numbers) in the features of the step before it:
  - `gex:scvi`: scVI (`SCVITOOLS_SCVI`), by default on the counts of the genes `gex:pca` selects, sharing its
    `log1pnorm` and `hvg` tasks. Batch `--scvi_batch_key` (default `--batch_key`), further covariates
    `--scvi_categorical_covariate_keys` and `--scvi_continuous_covariate_keys`, and the network and training
    parameters `--scvi_n_latent` (10), `--scvi_n_hidden` (128), `--scvi_n_layers` (1), `--scvi_dropout_rate` (0.1),
    `--scvi_gene_likelihood` (`zinb`), `--scvi_max_epochs` (scvi-tools' heuristic), `--scvi_batch_size` (128) and
    `--scvi_lr` (0.001): scvi-tools' defaults;
  - `gex:scanvi`: scANVI (`SCVITOOLS_SCANVI`), continuing the scVI model of the run's `scvi_*` values (which a
    `gex:scvi` run with the same values shares), with the labels of `--scanvi_label_key` (default `--label_key`);
    cells without a label are kept. `--scanvi_max_epochs` (scvi-tools' default for a pretrained model);
  - `atac:peakvi`: PeakVI (`SCVITOOLS_PEAKVI`), by default on the counts of the peaks `atac:lsi` selects, without a
    TF-IDF. `--peakvi_batch_key`, `--peakvi_n_hidden`, `--peakvi_n_latent` (scvi-tools' defaults, from the peaks) and
    `--peakvi_max_epochs` (500, with early stopping);
  - `multiome:multivi`: MultiVI (`SCVITOOLS_MULTIVI`) of a multiome dataset's shared cells, from the counts in the
    features of its `gex_run` and `atac_run`. `--multivi_batch_key`, `--multivi_n_hidden`, `--multivi_n_latent` and
    `--multivi_max_epochs` (500, with early stopping);
  - engines `--scvi_engine`, `--scanvi_engine`, `--peakvi_engine` and `--multivi_engine`. On the Sanger farm their
    GPU tasks ask for 10000 MB of GPU memory, which V100s can take.

  A run that normalises without selecting on the normalised values is refused: the models never read them. A
  dataset without the batch column counts as one batch. Each trained model is published in its folder's
  `models/tasks/<task>/` (`model.pt`, as scvi-tools saves it without the data, and `history.csv`, the training
  curves), once per task, and listed in `index/models.csv`.
- The scvi-tools image (`docker/scvi-tools/environment.yml`, conda only: PyTorch 2.12 for CUDA 12.9, mudata) and
  modules `scvitools/scvi`, `scvitools/scanvi`, `scvitools/peakvi` and `scvitools/multivi`, at 0.1.0, each with an
  `engine` input.
- Test profile `test_models`: the four models on a pooled multiome dataset, scored; `tests/gpu.nf.test` runs it on
  the GPU.
- **Docs:** scVI, scANVI, PeakVI and MultiVI pages, and the scVI integration page, with PBMC10K's and the PBMC pair's
  figures; the outputs reference describes `models/`.
- **Spatial routes** read the cells' coordinates, `obsm[--spatial_key]` (default `spatial`), and find neighbours
  within each tissue section, the obs column `--slice_key` (default `sample`; pooling adds it, and a dataset without
  it is one section). Each reads every gene by default and reports `cross_slice_neighbours` (0) in its summary:
  - `gex:resolvi`: ResolVI (`SCVITOOLS_RESOLVI`, `scvi.external.RESOLVI`), which models each cell's counts as its
    own expression plus what its spatial neighbours and the background leaked into it. `--resolvi_batch_key`
    (default `--batch_key`), `--resolvi_n_neighbors` (10), `--resolvi_n_latent` (10), `--resolvi_n_hidden` (32),
    `--resolvi_n_layers` (2), `--resolvi_dropout_rate` (0.05), `--resolvi_dispersion` (`gene`),
    `--resolvi_gene_likelihood` (`nb`), `--resolvi_max_epochs` (50), `--resolvi_batch_size` (512) and `--resolvi_lr`
    (0.003): scvi-tools' defaults. Cells without counts are left out of training and placed at the origin, with a
    warning;
  - `gex:scviva`: scVIVA (`SCVITOOLS_SCVIVA`, `scvi.external.SCVIVA`), which models each cell with its niche: the
    cell types of its `--scviva_k_nn` (20) nearest cells and their expression in the embedding of the run's scVI
    step, which a `gex:scvi` run with the same steps and values shares. Labels `--scviva_label_key` (default
    `--label_key`; cells without one form their own type, `unlabelled`), `--scviva_batch_key`, `--scviva_n_latent`
    (10), `--scviva_n_hidden` (128), `--scviva_n_layers` (1), `--scviva_gene_likelihood` (`poisson`) and
    `--scviva_max_epochs` (scvi-tools' heuristic);
  - `gex:banksy`: BANKSY (`PYBANKSY_BANKSY`, pybanksy 1.3.5 on CPU) of the log-normalised expression: each cell's
    expression beside its neighbours' mean and gradient, weighted by `--banksy_lambda` (0.2), then a PCA.
    `--banksy_k_geom` (15), `--banksy_max_m` (1) and `--banksy_n_comps` (20). pybanksy finds neighbours among all the
    cells it is given, so each section is moved clear of the others first;
  - engines `--resolvi_engine` and `--scviva_engine` (`auto`: GPU); BANKSY has no GPU path.

  A dataset that a spatial run applies to must have coordinates: the launch stops after the datasets are inspected,
  naming it and the runs (`ANNDATA_INSPECT` counts the coordinates' columns, `n_spatial_dims`). ResolVI's and
  scVIVA's models are published in `models/tasks/` like the other scvi-tools models.
- **Figures on the coordinates:** with `--umap`, every folder whose dataset has coordinates gets
  `plots/spatial/<colour>.png`, the cells at their coordinates with a panel per section, one figure per colour (one
  colour scale across the sections), and the report shows them under "Coordinates". A colour named `spatial` is
  refused, as it would share that folder.
- The pybanksy image (`docker/pybanksy/environment.yml`, conda only: pybanksy is on bioconda only) and modules
  `scvitools/resolvi`, `scvitools/scviva` and `pybanksy/banksy`, at 0.1.0. `anndata/inspect` counts the coordinates'
  columns (`--spatial-key`), `scanpy/plotembedding` draws the cells at them (`--spatial-key`, `--slice-key`) and
  `report/html` takes `spatial_figure` items; all stay at 0.1.0, since no module is published yet.
- Test profile `test_spatial`: two synthetic tissue sections, one alone and both pooled, with every spatial route,
  scored, and a test that the spatial runs stop a launch on objects without coordinates; `tests/gpu.nf.test` runs it
  on the GPU. The synthetic data adds `spatial.h5ad` and `spatial_s2.h5ad` (`tests/data/make_test_data.py`).
- `examples/runs_resolvi_grid.yml`: tic-3970's 96 ResolVI runs as a runs sheet.
- **Docs:** a Spatial embedding step in Methods, with ResolVI, scVIVA and BANKSY pages; the references describe the
  spatial routes, parameters and figures.
- **Scaling** (`scale: zscore` or `scale: robust` in a `gex:pca` entry): a step just before the PCA, after the
  regression if any, that scales each selected gene, across all cells or within each group of the obs column
  `--scale_by` (such as the sample), with scanpy's `pp.scale` once per group (`zscore`) or as (x − median) /
  (1.4826 MAD), with the standard deviation where the MAD is 0 (`robust`); both clip at `--scale_max_value` (10).
  Run names without a `name` get `_scale` (`pca_scale`). New module `scanpy/scale` (`SCANPY_SCALE`), at 0.1.0, CPU
  only; the `test_integrate` profile scales within each sample of the pooled dataset. Docs: a Scaling page under
  Batch correction.
- **Pearson residuals and Shifted CLR** (`normalize: pearson_residuals` or `normalize: pflog` in a gex entry): two
  normalisations whose output is dense, so they come after a selection on the counts (`select_on` defaults to
  `counts` for them, and `normalized` is refused) and write only the selected genes, with totals, centring and
  overdispersion over every gene. Analytic Pearson residuals (scanpy's `experimental.pp.normalize_pearson_residuals`)
  take `--pearson_residuals_theta` (100) and `--pearson_residuals_clip` (unset: √cells); PFlog (scanpy 1.13's
  `pp.normalize_shifted_clr`) takes `--pflog_alpha` (unset: estimated from the counts). A selection before them needs
  a count flavour, and `--hvg_flavor` takes `pearson_residuals` (scanpy's `experimental.pp.highly_variable_genes`).
  New modules `scanpy/pearsonresiduals` and `scanpy/pflog`, at 0.1.0, CPU only, and a scanpy 1.13.1 image
  (`docker/scanpy-1.13/environment.yml`, conda only, Python 3.13) for PFlog; `test_steps` runs both. Docs: the two
  method pages leave "planned".

### Changed
- **`pca_scale` is retired** (breaking): `scale: zscore` gives the same z-scores, clipped at 10, as a step of its
  own, whose scaled matrix is published in `processed/`. A runs sheet or launch that sets `pca_scale` is refused.
  The `scanpy/pca` and `rapidssinglecell/pca` modules keep their `--scale` option for users' `ext.args`.
- **scib scores datasets with one batch when their cells have labels**, with the bio-conservation metrics only
  (no baseline, no PCR comparison); before, only datasets with two or more batches were scored. A dataset whose
  object has no `--batch_key` column (a sample on its own) counts as one batch instead of failing.
- **The modules' cache folders are per user** whatever `TMPDIR` is: `NUMBA_CACHE_DIR` and `MPLCONFIGDIR` go under
  `${TMPDIR:-/tmp}/nxf-<uid>`. Where LSF passes `TMPDIR=/tmp`, tasks used `/tmp/numba` and `/tmp/matplotlib`, which
  may belong to another user ("/tmp/matplotlib is not a writable directory"). Every module script changes, so a
  `-resume` reruns every task.

## 0.1.1 (2026-12-18)

One module per engine, modules without `meta` ready for the registry, and one Methods section in the docs.

### Added
- **Roadmap** page in the developer docs (docs/developers/roadmap.md): each release after 0.1.0 (0.1.1 to 0.5.0),
  what it must settle first, and the methods not yet scheduled.

### Changed
- **GPU steps run as processes of their own:** `RAPIDSSINGLECELL_PCA`, `RAPIDSSINGLECELL_NEIGHBORS`,
  `RAPIDSSINGLECELL_UMAP`, `CUPY_LSI` and `CUPY_SPECTRAL`, from modules of the same names. GPU tasks show under these
  names in the log and in `software_versions.yml`, and a config's `withName` selector for the CPU process
  (`'.*:ATAC_LSI'`) no longer matches them: name both (`'.*:ATAC_LSI|.*:CUPY_LSI'`). The Routes and steps page lists
  every step's processes. The CPU modules (`scanpy/pca`, `scanpy/neighbors`, `scanpy/umap`, `atac/lsi`,
  `snapatac2/spectral`) have no GPU path any more.
- **Modules have no `meta` input:** each declares only what its script or config reads (`nnz` where memory follows
  the stored values; `engine` in `scibmetrics/benchmark`, which runs on both engines in one image), and the
  workflows join everything else back by `id`. All 24 modules are at version 0.1.0, with `meta.yml` files that pass
  `nextflow module validate`, ready for the registry.
- **Docs: one Methods section.** The method pages are under Methods › step › method (feature selection,
  normalisation, embedding, batch correction), without the gex and atac levels, and each step's table has a Routes
  column. The old URLs redirect to the new pages (jekyll-redirect-from). Spectral (gex) and Spectral (atac) are one
  Spectral page, with RNA as a planned section.
- **Docs: Shifted CLR replaces CLR** (both planned): scanpy 1.13's PFlog, the log of counts with a pseudocount set by
  the overdispersion, centred per cell. It and Pearson residuals warn that their output is dense (100,000 cells ×
  36,601 genes take about 14.6 GB).
- The maintainer notes are `AGENTS.md` (was `CLAUDE.md`), which Claude Code and other coding agents read.

## 0.1.0 (2026-12-18)

First release: the routes nf-metacells computed itself, and the infrastructure every later route builds on
(docs/developers/architecture.md).

### Added
- **Datasets:** samplesheet with `id, dataset, gex, atac, metadata, split_by`.
  - Rows that share `dataset` are pooled (adata-cli concat), and a sample may be in several datasets.
  - `split_by` cuts one object into one dataset per value of an obs column.
  - Multiome datasets (rows that give both modalities): `--multiome_mode shared` (the default) embeds gex and atac
    on the cells both have, as two datasets with the same cells in the same order (`<name>.shared.gex` and
    `<name>.shared.atac`, cut by ANNDATA_INTERSECT), whose runs share one folder: one listing, one figure set and
    one scib table, each run scored against its own modality's baseline. `independent` embeds each modality on its
    own cells, in `<folder>/gex` and `<folder>/atac`; `all` does both. Under `shared`, a multiome dataset with a
    sample that gives one modality stops the launch; under `all`, such samples are left out of the shared cells,
    with a warning. A dataset with one modality runs on its own cells, whatever the mode. Test profile
    `test_multiome`.
  - `examples/` holds an example of every input file (samplesheet, runs sheet, cell metadata), explained in its
    README.
- **Ingest:** once per sample, with adata-cli 0.18. 10x `.h5`/mtx inputs are converted, cell metadata (the
  samplesheet's `metadata` column) attached and barcodes made unique (`--barcode_delimiter`, which keeps the original
  names in obs `original_obs_names`, or the column `--original_names_key` names: objects often have a `barcode`
  column already). RNA features are named by gene id, with the symbols in `var['gene_symbols']`.
- **Routes:** a route names an embedding, and each of its runs chains a feature selection and a normalisation
  before it, each a step of its own (docs/selection, docs/normalisation):
  - `gex:pca`: by default `log1pnorm` (normalise each cell's total, then log1p) → `hvg` (highly variable genes) →
    PCA. Normalisation and selection run with scanpy on CPU, PCA with scanpy or rapids-singlecell. Genes without
    counts are left out before the selection, as scanpy's `recipe_zheng17` does: `cell_ranger`'s percentile bins
    failed when more than 10% of the genes had none (PBMC10K). The GPU PCA leaves out any gene without values it is
    given (rapids-singlecell refuses them);
  - `atac:lsi`: by default `accessible` (the most accessible peaks, snapATAC2) → `tfidf` → SVD, with SciPy or CuPy.
    The TF-IDF is muon's formula, on CPU; it divides by the cell's counts over every peak, as in Signac, and scales
    the stored values in place, with no copy of the matrix (muon's diagonal products failed on the GPU at 1.35e9
    non-zeros). On CPU, ARPACK's sparse products use every thread (same result, 2.5–3.5x faster on 8 CPUs); the SVD
    is seeded by `--seed`;
  - `atac:spectral`: by default the same selection and TF-IDF → spectral embedding: snapATAC2's full cosine graph,
    matrix-free, with every feature weighing 1 (the weighting is the normalisation step's), with snapATAC2 or a CuPy
    port. Both engines embed cells similar to no other cell at the origin, and the step summary counts them
    (`n_isolated`). snapATAC2 alone gives each such cell an eigenvalue-1 component of its own (6 of 27 components on
    a 115,503-cell object, which inflated scib's PCR comparison), and fails on a cell whose features no other cell
    has. A run that keeps no component fails;
  - the two ATAC routes share their selection and TF-IDF: the 100,000 most accessible features after leaving out the
    0.5% most and least accessible. snapATAC2's own default, 500,000, is sized for tile matrices and keeps nearly
    every peak of a peak matrix.
- **Normalisation and feature selection** are chosen per runs-sheet entry: `normalize` (`log1pnorm`, `tfidf` or
  `none`), `select` (`hvg`, `accessible` or `none`) and `select_on` (`counts`: the selection first, on the counts;
  `normalized`: after the normalisation, on its output). They can be grid axes. A combination that cannot run stops
  the launch with a message: a step of the other modality, `select_on: normalized` without a normalisation,
  `select_on` with `select: none`, `hvg_flavor` `seurat` or `cell_ranger` on the counts, or a parameter no step of
  the entry reads. Runs that agree on a step and the steps before it, in order, share its task. Test profile
  `test_steps`.
- **Processed matrices:** the matrix each embedding read (its normalisation's or selection's output: `X` only,
  float32 CSR, with the selection's statistics) is published once per task that wrote it, in
  `<dataset>/processed/tasks/<task>.h5ad`, listed with its steps and parameters in `processed/processed.csv` and in
  `index/processed.csv`. `embeddings/embeddings.csv` names each run's file in a `processed` column.
- **Runs:**
  - a runs sheet (`--runs`, YAML/JSON, required) with hyperparameter grids and dataset filters. It and the
    samplesheet must agree, or the run stops before any task with every problem listed: a route with no data, data
    with no route, a `datasets:` pattern that matches no dataset of its route's modality (a split dataset's parts are
    `<name>.<value>`), a sample listed with different files, or `split_by` on a dataset of several rows;
  - defaults: 5,000 highly variable genes, 100,000 ATAC features, 50 components for PCA, LSI and spectral, and
    seed 4;
  - steps shared between runs run once;
  - `runs.csv`, at the top of `--outdir`, maps run names to their routes, steps and parameters.
- **Engine:** `--engine cpu|gpu|auto` and per-tool engines; Sanger GPU requests in `-profile sanger`.
- **kNN graphs:** every embedding task gets an exact kNN graph (scanpy with scikit-learn's search, or
  rapids-singlecell's `brute`; `--neighbors_n_neighbors`, default 15, Euclidean; `--neighbors_engine`, `auto` = GPU),
  with or without `--umap`. Runs that share an embedding share its graph. It is published as two scipy sparse
  matrices, `neighbors/connectivities/<run>.npz` and `neighbors/distances/<run>.npz`, for clustering. Exact search
  because on PBMC10K scanpy's default, pynndescent, kept only 94% of the exact neighbours
  (cellgeni/rapids-comparison).
- **Figures:** a UMAP of every run (`--umap`, on by default), drawn from its kNN graph, with figures coloured by obs
  columns and genes (`--plot_color_by`, scanpy's `color`; a gene by id or symbol), side by side (framed panels, with
  the legend on the last one) and per run, filed by colour: `plots/<colour>[.<page>].png` and
  `plots/<colour>/<run>.png`.
- **Scores:** scib-metrics 0.6.3 for datasets with two or more batches (`--scib`), with the cell labels of
  `--label_key` (default `celltype`), on a stratified subsample (`--scib_fraction`). Only the cells with a label are
  scored; when no cell has one, every cell gets the label-free metrics (iLISI, kBET over all cells, PCR comparison),
  and the table has no Total. PCR comparison scores against an unintegrated baseline, `gex:pca` or `atac:lsi` with
  the pipeline's parameters: a hidden reference, computed only for the datasets scib scores and never listed as a
  run, that shares the tasks of a run with the same parameters. Its names, `pca_baseline` and `lsi_baseline`, are
  reserved. Each embedding is scored once, for every run that shares it. Outputs are a table with a row per run and
  scib-metrics' results figure, both unscaled.
- **Outputs** (docs/reference/outputs.md):
  - a folder per dataset: each named dataset (a split one has a folder per part), then the samples, under
    `samples/` when named datasets exist; a multiome dataset has its shared cells there and its runs on each
    modality's own cells in `gex/` and `atac/` inside it;
  - a shared folder holds each modality's counts object with its runs' embeddings and UMAPs
    (`<name>.shared.gex.h5ad`, `<name>.shared.atac.h5ad`) in place of a slim object, and the runs of both modalities
    in its listings, numpy files, figures and scib table;
  - in each: the dataset's counts object (an input used as it is too) and one slim object,
    `<dataset>.embeddings.h5ad`, with the cell names, obs and every run's embedding (`X_<run>`) and UMAP
    (`X_umap_<run>`), and no count matrix;
  - a listing per kind of entry, a CSV and a JSON: `embeddings/embeddings.csv` (each run's route, the task that
    computed it, which runs that share an embedding have in common, and every parameter of the run),
    `neighbors/neighbors.csv` and `umap/umap.csv` (each run's embedding, task and parameters); the JSON adds every
    step's summary, in route order;
  - every run's embedding and UMAP is also a numpy file, `embeddings/runs/<run>.npy` and `umap/runs/<run>.npy`, and
    its kNN graph two npz files, with rows in the order of the folder's `obs_names.txt`, so one run loads without
    the others;
  - `index/` holds `datasets.csv`, `embeddings.csv` (each run's obsm key, its
    numpy and npz files and counts object, for nf-metacells, and its parameters in one `params` column,
    `key=value` pairs joined by `;`), `processed.csv` and `scib.csv`;
  - `software_versions.yml`, nf-core's collated versions file, gives every tool's version and the pipeline's;
    Nextflow's reports are no longer written (`-with-trace` and the others still give them);
  - `--assemble` (off by default) adds the counts object with every embedding and UMAP, `<dataset>.assembled.h5ad`
    (an obsm entry the dataset already has under the same name is replaced, with a warning);
  - a dataset is built as soon as its own samples are ingested, and its figures, scores table and objects are made
    as soon as its own runs are done, whatever the other datasets' progress.
- **Starting from embeddings:** `--embeddings <sheet>`, in place of `--input` and `--runs`, takes existing
  embeddings (obsm entries of `.h5ad` files or `.zarr` stores) with their datasets' counts objects, and makes the
  UMAPs, figures, scib scores (against a baseline computed from the counts objects) and slim objects as a full run
  does. A row's optional `params` (`key=value` pairs joined by `;`) gives its run's parameters, which the listings
  show as a full run's. A previous run's `index/embeddings.csv` works as it is, parameters included. The rows are
  checked together before any task, an embedding must hold every cell of its counts object, and the counts objects
  are not copied. Test profile `test_embeddings`.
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
- **Modules:** 19 typed modules under `modules/cellgeni/` following the nf-core typed-records proposal, with nf-tests.
  Their versions stay at 0.x until they are stable: a breaking change bumps the minor version (0.1.2 to 0.2.0),
  anything else the patch; none is published yet. ANNDATA_ASSEMBLE 0.1.2 adds a slim mode (`--slim`: obs and obsm only), writes a table and a JSON list of its
  entries with their step summaries, takes the obsm key to read from each object (`keys`), reads only that entry and
  the cell names, and writes each entry as a numpy file (`--arrays`). 0.2.0 adds extra columns per entry (`fields`),
  a listing per group of entries (`groups`), several step summaries per entry (`summary_names`), and kNN graphs
  (key `obsp`), aligned by cell name and written as npz files. SCANPY_NEIGHBORS 0.2.0 (nf-metacells' 1.0.0 on typed
  records, exact search on both engines) is new, and SCANPY_UMAP 0.2.0 draws a UMAP from a given graph.
  SCANPY_LOG1PNORM 0.1.0, SCANPY_HVG 0.1.0 and ATAC_TFIDF 0.1.0 are new; ATAC_LSI 0.3.0 is the SVD of its input
  (`--matrix-key`), SNAPATAC2_SPECTRAL 0.3.0 the spectral embedding of its input with feature weights of one,
  SNAPATAC2_SELECTFEATURES 0.1.2 writes the selected features with `--subset`, and SCANPY_PCA 0.1.2 takes a matrix
  key and an optional feature mask. SCANPY_PREPROCESS is gone. ANNDATA_INTERSECT 0.1.0 is new: two objects cut to
  the cell names they share, both in the first one's order (adata-cli's `subset` keeps each object's own order).
- **Testing on the Sanger farm:** `tests/scripts/run_tests.sh` submits every test as LSF jobs: the module nf-tests
  and one pipeline test per test profile (`tests/main.nf.test`, snapshotting the published files and checked by
  `tests/scripts/check_outputs.py`) in CPU shards, GPU tests for the six GPU-capable modules and for `test_multiome`
  with `--engine gpu` (`gpu.nf.test`), and the Python tests in every image they need. Each job is a `.bsub` file in
  `tests/scripts/` that also runs on its own. GitHub runs lint and the CPU Python tests.
- **Test data in iRODS** (`/archive/cellgeni/tests/nf-sc-embedding/v1/`): `nextflow run tests/fetch_data.nf`
  downloads it into `tests/data/` with `cellgeni/irods/getfile`, checking each file's MD5; `make_test_data.py` still
  writes it anywhere else.
- **`examples/run_pipeline.bsub`:** the pipeline as an LSF head job on the Sanger farm.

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
- Normalisation and feature selection are steps of their own (`log1pnorm`, `hvg`, `tfidf`, `accessible`), in place of
  `preprocess` (gex) and `selectfeatures` (atac), and LSI no longer computes its TF-IDF. Task names, the `steps` of
  `runs.csv` and the run listing in the log change accordingly (`log1pnorm > hvg-01 > pca-01`), and
  `embeddings.csv` gains `processed`, `normalize`, `select` and `select_on` columns.
- Renamed parameters: `--normalize_target_sum` is `--log1pnorm_target_sum`, and `--select_n_features`,
  `--select_filter_lower_quantile` and `--select_filter_upper_quantile` are `--accessible_n_features`,
  `--accessible_filter_lower_quantile` and `--accessible_filter_upper_quantile`. A runs sheet with the old names
  fails validation.
- Removed parameters: `--preprocess_engine` (normalisation and selection run on the CPU), and
  `--spectral_distance_metric` and `--spectral_sample_size`: the spectral embedding has no Jaccard similarity and no
  Nyström sampling, which ignored feature weights.
- `runs.csv` is at the top of `--outdir` (was `index/runs.csv`), shared by every dataset and sample, and a launch
  from embeddings writes it too, from the sheet's `params`.
- Figures are filed by colour: the side-by-side figure is `plots/<colour>[.<page>].png` (was
  `plots/compare.<colour>[.<page>].png`), and each run's is `plots/<colour>/<run>.png` (was
  `plots/<run>.<colour>.png`), so a folder holds one colour however many runs there are (SCANPY_PLOTEMBEDDING 0.2.0).
- Output folders put the dataset first: `<dataset>/` (and `<dataset>/gex/`, `<dataset>/atac/` for a multiome
  dataset's runs on each modality's own cells) in place of `gex/<dataset>/` and `atac/<dataset>/`. Figures, scib
  tables and listings are per folder.
- `embeddings/`, `neighbors/`, `umap/` and `processed/` hold only their listings (CSV and JSON) at the top, and the
  files in subfolders named by what they hold: `embeddings/runs/<run>.npy` (was `embeddings/<run>.npy`),
  `neighbors/connectivities/<run>.npz` and `neighbors/distances/<run>.npz` (was
  `neighbors/<run>.connectivities.npz` and `.distances.npz`), `umap/runs/<run>.npy` and
  `processed/tasks/<task>.h5ad`. `obs_names.txt`, the row order of every array, is at the folder's top (was
  `embeddings/obs_names.txt`).
- Run names are unique across modalities (a shared folder holds the runs of both): two entries of different
  modalities that make the same name stop the launch.
- `shared` is reserved as a dataset or sample name, and `shared`, `gex` and `atac` as `split_by` values.
- The test data files are no longer in git: fetch them (`nextflow run tests/fetch_data.nf`) or write them
  (`tests/data/make_test_data.py`) before running a test profile.
- The spectral embedding reads the TF-IDF by default, not the IDF-weighted counts inside snapATAC2, so its
  embeddings differ from earlier builds. LSI and PCA give the same embeddings as before on CPU.
