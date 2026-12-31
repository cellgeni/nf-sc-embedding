---
title: Roadmap
parent: Developers
nav_order: 4
---

# Roadmap
{: .no_toc }

The plan after release 0.1.0 (2026-12-18), release by release, as the maintainer set it on 2026-12-18. No request is
waiting on a particular method, so the order inside a release is open. What came before 0.1.0 is in
[Architecture](architecture.md#roadmap).

**Released so far:** 0.1.1 (2026-12-18), and 0.5.0 (2026-12-19), which holds everything planned below for 0.2.0 to
0.5.0, with 0.6.0's scaling step and dense normalisations; 0.2.0 to 0.4.0 were never released. The modules were
published to the registry with 0.5.0, each at 0.1.0.

1. TOC
{:toc}

## How a release is made

- **Plan first:** every choice a user sees (runs-sheet keys, defaults, output and module names, figure style) is put
  to the maintainer with concrete examples before any code.
- **Branches:** one per piece of work, atomic commits, merged into `dev`; `main` moves only at a release.
- **Checks:** the farm tests (`tests/scripts/run_tests.sh`), including GPU tests for every GPU path; a run on
  REQ-85978, checked with `tests/scripts/check_outputs.py`; the method's page on the docs site.
- **Versions:** semver at 0.x: a breaking change bumps the minor version, anything else the patch. Each release gets
  notes on GitHub, and the docs site, built from `main`, follows the releases.

## 0.1.1: modules in the registry, one Methods section

Released on 2026-12-18, without publishing the modules: all 24 were at 0.1.0 and passed the registry's dry run.
They were published with 0.5.0 (2026-12-19), with the 19 modules added since: 43 in all, each at 0.1.0.

### Helpers stay out of `lib/`

Answered (2026-12-18): `baselineRuns`, `baselineSpecs`, `matchesAny`, `resolveEngine` and `runSpecs` stay in
`workflows/routes.nf`.

- **Includability:** Nextflow puts only the launched project's `lib/` on the classpath. When nf-metacells includes
  `main.nf`, its own `lib/` loads, not ours, so the calls would fail unless every includer passed `-lib`.
- **Nextflow's advice:** its strict-syntax guide says "Helper functions should be defined as standalone functions in
  Nextflow. Custom types should be moved to the lib directory", and presents `lib/` as a place to keep Groovy code
  "temporarily … until it can be updated".
- **Types:** `lib/` classes are plain Groovy, so they cannot use `RunSpec` and the other record types of
  `workflows/types.nf`, and the type checker does not check them.

A spike confirmed the first point (2026-12-18): with `matchesAny` in a `lib/` class, `main.nf` still ran on its
own, but a script in another folder that included it failed to compile ("`Helpers` is not defined") unless it
passed `-lib`. [Architecture](architecture.md#repository-layout) records the answer.

### One module per engine, no `meta`, published at 0.1.0

The modules follow two new design rules (AGENTS.md): a process declares only what it uses, and each engine has its
own module. Nineteen modules become 24:

| CPU module (keeps only its CPU path) | New GPU module | Its script takes over |
|---|---|---|
| `scanpy/pca` | `rapidssinglecell/pca` | the GPU path of `scanpy_pca.py`, with its masking of genes without counts |
| `scanpy/neighbors` | `rapidssinglecell/neighbors` | the brute-force kNN, diagonal dropped |
| `scanpy/umap` | `rapidssinglecell/umap` | the GPU UMAP |
| `atac/lsi` | `cupy/lsi` | the CuPy svds of `atac_lsi.py` |
| `snapatac2/spectral` | `cupy/spectral` | the CuPy port in `snapatac2_spectral.py` |

- **GPU modules:** each has a self-contained script, the RAPIDS image, label `process_gpu` and `accelerator 1` in
  the module itself, so a registry user needs no config to get the GPU. The CPU scripts lose their `--gpu` branches.
- **`scibmetrics/benchmark`** runs on both engines in one image (jax with CUDA 12), so it takes an explicit
  `engine: String?`: the module sets `accelerator` from it (check first that a directive can read a record field, as
  `tag id` does; otherwise config sets it by name), and the script passes `--gpu`.
- **No `meta`:**
  - outputs no longer pass it through, and the workflows already join outputs back by `id`;
  - `nnz: Long?` stays as an input on the modules whose memory config reads it (concat, split, log1pnorm, hvg,
    tfidf, the PCA, LSI and spectral modules of both engines, selectfeatures, plotembedding, intersect, assemble).
- **Config:** `process_gpu` keeps `--nv`, keyed on `task.accelerator`, and loses its `meta?.engine` closure;
  `conf/sanger.config` is unchanged; the memory closures read `nnz`, and their patterns add the GPU modules with
  their CPU counterparts' factors.
- **Workflows:** each of the five steps splits its tasks by resolved engine, calls the CPU or the GPU module, mixes
  the outputs and joins them back by `id`. `resolveEngine` and the engine parameters do not change.
- **Tests:**
  - each `gpu.nf.test` moves to its GPU module, still tagged `gpu`;
  - the CPU tests and scib's GPU test drop `meta` (scib's passes `engine: 'gpu'`);
  - the Python tests import the GPU code from its new scripts.
- **Versions:** all 24 modules get `version: 0.1.0`, since none is published yet. `meta.yml` and the READMEs drop
  `meta`, document `nnz` and `engine`, and give the GPU modules the keywords `gpu` and `rapids`.
- **Publishing:**
  - `nextflow module publish -dry-run` on all 24;
  - then, with the maintainer's go-ahead and token, the real publish (a published version never changes);
  - the pipeline keeps including its own sources from `modules/cellgeni/`.
- **Visible to users:** GPU tasks are named `RAPIDSSINGLECELL_*` and `CUPY_*` in `software_versions.yml` and in
  `withName` selectors. On REQ-85978 every task reruns, since `meta` leaves every task hash.

### A Methods section

The method pages move under one Methods section, without gex and atac levels or prefixes:

| Step page | Method pages |
|---|---|
| `docs/methods/selection/` | Highly variable genes, Accessible features |
| `docs/methods/normalisation/` | log1p(total), TF-IDF, Shifted CLR, Pearson residuals |
| `docs/methods/embedding/` | PCA, LSI, Spectral, NMF, scVI |
| `docs/methods/batch-correction/` | Harmony, Residual regression, scVI integration |

- **Tables:** each step page's table loses the Modality column and gains **Routes**: the routes that use the method
  (for example TF-IDF: `atac:lsi`, `atac:spectral`). Embedding keeps Kind (factorization or generative) as a column.
- **Merged and moved text:** the gex and atac Spectral pages become one page. The text of the gex, atac,
  factorization and generative index pages moves into the step pages.
- **Links and redirects:** every link to the old paths changes, and `jekyll-redirect-from` keeps the 0.1.0 URLs
  working.

### Shifted CLR

The CLR page becomes Shifted CLR, the PFlog transform of scanpy ≥ 1.13's `pp.normalize_shifted_clr` (Booeshaghi et
al., 2026): T(x)ᵢ = log(1 + 4αxᵢ) − (1/D) Σⱼ log(1 + 4αxⱼ), with α the negative binomial overdispersion
(var = μ + αμ²), estimated from the matrix when not given. It is variance-stabilising, depth-invariant and
rank-preserving. It stays planned: the pipeline's images have scanpy 1.12.6.

Shifted CLR and Pearson residuals both get a warning: their output is dense, cells × genes × 4 bytes (100,000 cells
× 36,601 genes ≈ 14.6 GB), so they are not recommended for large datasets; selecting genes first limits it.

**Done when:** lint, `nextflow module validate` and the farm tests pass on all 24 modules; REQ-85978 gives 0.1.0's
results (CPU embeddings equal, GPU ones by kNN overlap); the docs site builds with no broken links and the old URLs
redirect; the modules are published. After the release, nf-metacells pins 0.1.1 (its own work: its config may name
the GPU processes).

## 0.2.0: classic batch integration, the report and one-batch scores

**Goal:** batch-corrected embeddings next to the unintegrated ones, scored by scib against the same baseline, so a
user can see what correction gains and what it costs.

| Method | Where it acts | CPU | GPU | Page |
|---|---|---|---|---|
| Harmony | on the PCA (gex) or LSI (atac): moves cells within soft clusters | harmonypy | rapids-singlecell `pp.harmony_integrate` | [Harmony](../methods/batch-correction/harmony.md) |
| Residual regression | on the expression, before PCA: regresses obs covariates out of each gene | scanpy `pp.regress_out` | rapids-singlecell `pp.regress_out` | [Residual regression](../methods/batch-correction/residuals.md) |

Candidates to settle with them: ComBat (scanpy `pp.combat`), BBKNN (native in scanpy 1.13 as `pp.bbknn`: a
neighbours step rather than an embedding) and Scanorama.

**To settle first, with examples:**

1. **How a runs sheet asks for Harmony.** The method pages say `gex:pca+harmony`, a route suffix. The alternative is
   a step after the embedding, chosen per entry like `normalize` and `select`:

   ```yaml
   - route: gex:pca
     integrate: harmony        # or [none, harmony] as a grid axis: one run plain, one corrected
   ```

   Either way the corrected run must share its PCA or LSI task with the plain one ("compute once"). A step key fits
   the design rule that routes are principles and steps are methods.
2. **How residual regression is asked for.** The page says route `gex:pca_regress` with `--regress_keys`. As a
   step, it would sit between the selection and PCA, with its covariates per entry (`regress_keys: [total_counts,
   pct_mito]`). Which covariates a user may name, and whether the batch is one of them, is part of the question.
3. **Which batch column Harmony reads:** `--batch_key` (default `sample`), which scib already reads, so one
   parameter means the batch everywhere; or a per-entry override for datasets where Harmony should correct
   something else (a chemistry, a lab).
4. **Names:** run names, obsm keys, the listing's new columns and the new modules' names.
5. **A public multi-batch dataset for the method pages:** PBMC10K has one batch, so it cannot show a correction.

**HTML report:** one page per results folder that shows, across runs, each dataset's figures, its scib table and
each run's parameters (`runs.csv`), and, if wanted, runtime and memory per task from the trace. To settle first,
with mock-ups: one report per results folder or per dataset, a self-contained HTML file or MultiQC, and what it
shows by default.

**Scores for datasets with one batch.** EVALUATE scores only datasets with two or more batches (`n_batches > 1`), so
a single sample, or a pooled dataset whose batch column has one value, gets no scores, even with labels. To settle
first, with examples on PBMC10K and REQ-85978's samples:

- **With labels:** scib's bio-conservation metrics. SCIBMETRICS_BENCHMARK already gives only those when the
  labelled cells are all in one batch; EVALUATE's filter is what leaves these datasets out.
- **Without labels**, candidates: agreement between runs (the overlap of their kNN graphs, as a runs × runs table),
  and neighbourhood preservation (how much of a reference's kNN graph each run keeps, against the dataset's
  baseline run or the expression it read).
- Where the scores go (the `scib/` folder or one of their own), their names, and whether they join the scib figure.

**Done when:** each method has CPU and GPU results that agree (by kNN overlap, not coordinates), module and pipeline
nf-tests (GPU included) and its page with a figure and scib scores; on REQ-85978, scib ranks the corrected runs
against the unintegrated baselines, the report shows them, and the single samples have scores.

### As built (2026-12-19), released in 0.5.0

The maintainer asked for the work to go on without questions (2026-12-18), so these follow the leanings above and
wait for review before the release:

1. **Harmony is a step**, the runs sheet's `integrate: harmony | none` (a grid axis like `normalize`), after any
   route's embedding. The corrected and the plain run share every task up to the embedding; INTEGRATE runs one
   Harmony task per distinct embedding task and parameters (`<dataset>.harmony[-NN]`).
2. **Residual regression is a step**, `regress: <obs columns joined by commas> | none`, gex only, between the
   selection and the PCA. Its value is both the chain key and the step's parameter. `total_counts` and
   `n_genes_by_counts` are computed from the counts when missing; several columns must be numeric, one categorical
   column (a batch) may stand alone.
3. **Harmony's batch** is `--harmony_batch_key`, default `--batch_key`, overridable per entry. Runs that integrate
   leave out datasets with one `--batch_key` value, with a warning.
4. **Names:** runs without a `name` get `_regress` and `_harmony` (`pca_regress`, `lsi_harmony`); obsm `X_<run>` as
   for every run; modules `harmonypy/harmony`, `rapidssinglecell/harmony`, `scanpy/regressout`,
   `rapidssinglecell/regressout`, `anndata/knnagreement`, `report/html`; parameters `--harmony_theta` (2.0),
   `--harmony_max_iter` (10), `--regress_engine`, `--harmony_engine` (both `auto`: CPU), `--report` (true).
5. **The method pages' dataset with batches:** the PBMC pair, PBMC10K and 10x's "PBMC from a Healthy Donor -
   Granulocytes Removed Through Cell Sorting (10k)" (two donors, two instruments), RNA only, with CellTypist
   Immune_All_Low labels (`docs/_scripts/pbmc_pair/`).
6. **The report:** one self-contained `report.html` per results folder (standard-library Python, no MultiQC): a
   section per folder with its comparison figures, scib table and figure and kNN agreement, then `runs.csv`. No
   trace data.
7. **One-batch scores:** with labels, scib's bio-conservation metrics (no baseline); without, the kNN agreement of
   each pair of runs, `scib/<folder>.knn_agreement.csv` and `.svg` with `index/knn_agreement.csv`, for every folder
   with two or more runs (also batched ones), with `--scib`. Not in the scib figure. Neighbourhood preservation
   against a reference is left out.

ComBat, BBKNN and Scanorama are not in 0.2.0.

## 0.3.0: classic modality integration

**Goal:** one embedding per multiome dataset from both modalities, on the shared-cell folders, which already hold
both objects on the same cells in the same order.

- **Methods:** WNN (muon on CPU; a GPU version to look for), MOFA+ (mofapy2) and snapATAC2's `multi_spectral`.
- **To settle first:** how a run names its two inputs (a route such as `multiome:wnn` reading one gex and one atac
  run, or a step after them), whether the joint object is published as `.h5mu`, how scib scores a joint embedding
  (each modality's labels), and the figures.

**Done when:** the three methods on `test_multiome` and on a real multiome dataset, with their pages.

### As built (2026-12-19), released in 0.5.0

Built under the same instruction as 0.2.0's list; these wait for review before the release:

1. **Routes, not steps:** `multiome:wnn`, `multiome:mofa` and `multiome:spectral`. An entry names its inputs with
   `gex_run` and `atac_run`, both required, each a run of the sheet of that modality (a grid's run, not its base
   name). A multiome entry takes no chain keys, and runs wherever its `datasets` match a dataset with shared cells.
2. **What each reads:** WNN the two runs' final embeddings (after Harmony when they integrate); MOFA+ the matrices
   their embeddings read (`processed`, or the counts, through the selection's mask); the joint spectral the counts in
   those features, since snapATAC2 applies IDF itself (checked: its result on IDF-weighted input equals
   `tl.spectral`'s).
3. **WNN:** each embedding scaled to unit length per cell first (Seurat's `l2.norm` default; muon leaves it out), then
   muon's defaults (20 bandwidth neighbours, 200 candidates). k is `--neighbors_n_neighbors`, and the WNN graph is
   the run's kNN graph: NEIGHBORS takes it instead of computing one, and the UMAP is drawn from it. The run's
   embedding, for scib and the numpy files, is the graph's spectral embedding (`--wnn_n_comps`, 30).
4. **No `.h5mu`:** a multiome run belongs to its shared folder. Its embedding goes into both objects, its rows name
   the folder's gex dataset (`<name>.shared.gex.<run>`, modality `gex` in `index/embeddings.csv`; the route says
   `multiome:`), and FROM_EMBEDDINGS turns those rows back into multiome runs, with a kNN graph of their embedding.
5. **scib** scores multiome runs in the folder's table, against the gex baseline (with batches), or with bio
   conservation only (one batch, with labels).
6. **Defaults and names:** `--wnn_n_comps` 30, `--mofa_n_factors` 10 (Gaussian, centred, unscaled, `fast`
   convergence), `--multispectral_n_comps` 30, `--multispectral_weighted_by_sd` true, seed 4. Default run names are
   the steps, `wnn`, `mofa` and `multispectral` (`spectral` is the ATAC route's). Modules `muon/wnn`, `mofapy2/mofa`,
   `snapatac2/multispectral`; image `docker/muon` (conda only).
7. **CPU only:** no GPU WNN or MOFA+ (mofapy2's CuPy mode is not used), and the CuPy spectral port covers one
   modality.
8. **Figures:** PBMC10K (shared cells) on each method page, and on the step page the three with the `pca` and `lsi`
   runs they read. REQ-85978's sko pairs no sample, so PBMC10K is the real multiome dataset of this release.
9. **MOFA+ on PBMC10K** (10,849 cells, 5,000 genes, 100,000 peaks) took 8 h 16 min and 19.7 GB, after a first
   attempt ran out of its 18.5 GB; it kept 1.3 of its 8 CPUs busy on average, so a smaller CPU request would cost it
   nothing. The page's warning says so. WNN and the joint spectral embedding took about 3 min each.

## 0.4.0: deep models

**Methods:** scVI (`gex:scvi`), scANVI (with labels), biVI, PeakVI (`atac:peakvi`) and MultiVI (multiome).

- **biVI** ([pachterlab/CGCCP_2023](https://github.com/pachterlab/CGCCP_2023), "scVI extension for unspliced RNA")
  models nascent and mature counts together. It is a paper repository, not a package (last change 2025-05): it
  needs spliced and unspliced layers in the input, and its scvi-tools version has to be checked against 1.5.
- **What the release needs:**
  - an scvi-tools image (a Wave build of `docker/<image>/environment.yml`), on the GPU by default, with a small GPU
    memory request: scVI and ResolVI used 1–2 GB in tic-4101 and tic-3970;
  - the counts, checked to be integers (X is never assumed to hold them), and the batch and covariate columns;
  - long tasks (1–20 h per run in tic-4101 and tic-3970): a time-limit kill (LSF exit 140) moves to a longer queue
    instead of asking for more memory;
  - to settle first: which hyperparameters a runs sheet exposes, and whether trained models are published (their
    size, their names).

**Done when:** GPU timings on REQ-85978, and the tic-4101 grid (36 scVI configurations) reproduces as a runs sheet.

### As built (2026-12-19), released in 0.5.0

Built under the same instruction as 0.2.0's list; these wait for review before the release:

1. **Routes:** `gex:scvi`, `gex:scanvi`, `atac:peakvi` and `multiome:multivi`, with scvi-tools 1.5.3. **biVI is left
   out:** it is a paper repository, not a package, and needs spliced and unspliced layers the pipeline's inputs do not
   carry. It waits for a package, or for a request. The maintainer wants it later, perhaps as a pipeline of its own
   (2026-12-19). It came on 2026-12-20, as a route of this pipeline: see "biVI" below.
2. **What they read:** the counts (checked to be whole numbers) in the features of the step before them. At their
   defaults scVI and scANVI share `gex:pca`'s `log1pnorm` → `hvg` tasks (the PCA's genes), and PeakVI shares LSI's
   `accessible` selection, without a TF-IDF. scvi-tools' tutorials select with `seurat_v3` on the counts within
   batches; a runs sheet says so with `normalize: none`, `hvg_flavor: seurat_v3`, `hvg_batch_key`. A run that
   normalises without selecting on the normalised values is refused, since the model would not read them.
3. **scANVI continues scVI:** a `gex:scanvi` run has the steps `… → scvi → scanvi`, so it trains no scVI model of its
   own when a `gex:scvi` run has the same `scvi_*` values. Its labels are `--scanvi_label_key` (default
   `--label_key`); cells without a label are kept, unlabelled. The predicted labels are not written (the model has
   them).
4. **MultiVI** reads the counts in the features of its `gex_run` and `atac_run`, like the joint spectral embedding,
   on the shared cells.
5. **Batches and covariates:** `--scvi_batch_key`, `--peakvi_batch_key` and `--multivi_batch_key` default to
   `--batch_key`; `none` models no batch, and a dataset without the column counts as one batch (a single sample has
   no `sample` column). scVI also takes categorical and continuous covariates.
6. **Exposed hyperparameters,** at scvi-tools' defaults: scVI's `n_latent` (10), `n_hidden` (128), `n_layers` (1),
   `dropout_rate` (0.1), `gene_likelihood` (`zinb`), `max_epochs` (its heuristic), `batch_size` (128) and `lr`
   (0.001), which cover tic-4101's axes; scANVI's `max_epochs`; PeakVI's and MultiVI's `n_hidden`, `n_latent` (from
   the peaks) and `max_epochs` (500, with early stopping). `examples/runs_scvi_grid.yml` is tic-4101's grid, 36 runs
   that share one gene selection.
7. **Models are published,** always: `<dir>/models/tasks/<task>/` with `model.pt` (scvi-tools' save, without the
   data: 2–3 MB on the test data) and `history.csv`, named after the task, listed in `index/models.csv`.
8. **GPU by default** (`auto`), one image for both engines (`docker/scvi-tools`, conda only, PyTorch 2.12 for CUDA
   12.9, with V100 kernels): on the farm a GPU task asks for 10000 MB of GPU memory, so V100s take them too. Label
   `process_high` (16 h, doubled on a time-limit retry). Default run names: `scvi`, `scanvi`, `peakvi`, `multivi`.
9. **On REQ-85978** (pooled `sko`, `cub22-inference`'s L40S, 2026-12-19): scVI took 5 min (15,555 cells, 5,000
   genes, 400 epochs), scANVI 35 s (10 epochs) and PeakVI 4 min (17,888 cells, 100,000 peaks), at 1.6–5.6 GB peak
   memory, well inside the requests (8 GB plus 24 bytes per stored value, not re-measured). scib's totals: scANVI
   0.596 and scVI 0.580, above every PCA run (Harmony's best 0.534); PeakVI 0.443, beside LSI (0.455). **PeakVI
   stopped at epoch 51:** its validation ELBO was lowest after the first epoch while the training loss kept falling,
   so scvi-tools' early stopping (patience 50) ended it there. That is scvi-tools' default; a run can set
   `peakvi_max_epochs`, but no early-stopping switch is exposed.
10. **On PBMC10K and the PBMC pair** (`cub22-inference`'s L40S, 2026-12-19): on PBMC10K's 10,849 shared cells scVI
    took 3.6 min (400 epochs), scANVI 24 s, PeakVI 6 min (stopped at epoch 131) and MultiVI 13 min (epoch 229). The
    multiome step page's comparison figure now shows MultiVI's inputs too (`scvi`, `peakvi`), eight panels in all. On
    the PBMC pair, scib's totals: scANVI 0.597, Harmony 0.565, scVI 0.560; scVI mixes the samples more than Harmony
    (iLISI 0.65 against 0.47), and scANVI's bio conservation (0.53) is scored on the labels it trained on.

### biVI (built 2026-12-20, unreleased)

The maintainer asked for it after 0.5.0, with Velocyto counts from STARsolo for PBMC10K; the plan was agreed before
the code.

1. **Route `gex:bivi`:** `log1pnorm` → `hvg` → `bivi`, sharing `gex:pca`'s tasks, like scVI. The model
   reads `[unspliced | spliced]` counts of the selected genes, from `--unspliced_key` and `--spliced_key` (`X` or
   layers, several summed). `X` stays Cell Ranger's counts and is not read. A dataset without the matrices stops the
   launch, through ANNDATA_INSPECT's new `elements` (`anndata/inspect` 0.1.1).
2. **Module `bivi`** (`modules/cellgeni/bivi`, 0.1.1, published to the registry on 2026-12-31) and image
   `quay.io/cellgeni/bivi:0.1.1` (public), on the scvi-tools image (scvi-tools 1.5.3, PyTorch 2.12). Issue
   pachterlab/CGCCP_2023#5 asked the authors whether biVI may become a standalone package; they agreed on 2026-12-20,
   with the paper cited. The module first installed `BIVI/` from pachterlab/CGCCP_2023 at commit 8e4b6c9, whose
   `setup.py` pins scvi-tools 1.2.2 and leaves out `importlib_resources`.
   - **The bivi package** ([cellgeni/biVI](https://github.com/cellgeni/biVI), agreed and released as 0.1.1 on
     2026-12-31) is that folder with its git history and its model code unchanged. It is packaged with uv, as
     distribution `bivi`, import `BIVI`, BSD-2-Clause, crediting the authors and citing the paper.
   - Its dependencies are the ones the code imports: scvi-tools from 1.2.2 to the 1.5 series, and
     `importlib_resources`.
   - It is not on PyPI (the maintainer's decision), so the image installs it from its git tag.
3. **Hyperparameters:** `bivi_mode` (`bursty`, `extrinsic`, `constitutive`), `bivi_n_latent` (10), `bivi_n_hidden`
   (128), `bivi_n_layers` (3, the paper's), `bivi_dropout_rate`, `bivi_max_epochs` (scvi-tools' heuristic),
   `bivi_batch_size`, `bivi_lr`, `bivi_batch_key` (`--batch_key`) and `bivi_engine` (GPU by default); KL warm-up over
   half the epochs, train size 0.9.
4. **The bursty likelihood overflows:** its moment `var1/mu1**2` has a gradient in 1/μ³, infinite in float32 when a
   gene's unspliced mean falls below about 1.4·10⁻¹³. On PBMC10K one such step at epoch 213 made every weight NaN.
   The module skips each step whose gradients are not all finite (a Lightning callback clears them, so Adam leaves
   the weights), and the summary counts them (`skipped_steps`). Flooring the means at 10⁻⁶ instead gave the same
   final loss; skipping keeps biVI's likelihood as published. The report, with a reproducer and two possible fixes (a
   floor on the means, or float64 moments), is cellgeni/biVI#1 (2026-12-31), in the package's own issues, not the
   paper repository's (pachterlab/CGCCP_2023#6 was opened there by mistake and closed on 2026-12-31).
5. **Test data:** `test_splicing` reads synthetic `velocyto.h5ad` and `velocyto_s2.h5ad` (spliced, unspliced and
   ambiguous layers), written by `tests/data/make_test_data.py`. They are not in iRODS v1, so a farm test job makes
   them; whether to upload a v2 is the maintainer's call.
6. **Docs:** Methods › Embedding › biVI, with PBMC10K's and the PBMC pair's Velocyto counts from STARsolo (the
   `quay.io/cellgeni/starsolo:v4.4` wrapper; `docs/_scripts/bivi/`: `objects.sh` builds the objects with Cell Ranger's `X`, `run.sh` runs scVI and biVI's three
   modes, `collect_figures.py` draws the figure and writes `_data/bivi.json`).

## 0.5.0: spatial

**Methods:**
- ResolVI and scVIVA, both in scvi-tools 1.5 (`scvi.external`), in the deep models' image: ResolVI corrects
  segmentation errors, and scVIVA models each cell with its neighbourhood;
- BANKSY (pybanksy, CPU): each cell's expression with its neighbourhood's mean and a gradient filter, then PCA.

**What the release needs:**
- `--spatial_key` and `--slice_key`, failing early when coordinates are missing, so a spatial graph never spans
  slides with separate coordinate frames (tic-3970);
- spatial neighbours per slice;
- figures on the coordinates;
- a synthetic spatial test dataset.

**Done when:** the tic-3970 grid (96 ResolVI runs) reproduces as a runs sheet, and the three methods have pages.

### As built (2026-12-19), released in 0.5.0

Built under the same instruction as 0.2.0's list; these wait for review before the release:

1. **Routes:** `gex:resolvi` and `gex:scviva` (scvi-tools 1.5.3, `scvi.external`, in the deep models' image, GPU by
   default) and `gex:banksy` (pybanksy 1.3.5, CPU only, in an image of its own: pybanksy is on bioconda only, and
   GPL-3.0). Default run names: `resolvi`, `scviva`, `banksy`.
2. **Parameters:** `--spatial_key` (default `spatial`, Squidpy's key) and `--slice_key` (default `sample`, the column
   pooling adds, so a pooled dataset's sections are its samples). They are pipeline parameters only, not runs-sheet
   keys: they name the same things in every dataset. A dataset without the slice column is one section.
3. **Coordinates are checked before any run:** ANNDATA_INSPECT counts the columns of `obsm[--spatial_key]`
   (`n_spatial_dims`, carried by `Dataset`), and the launch stops on a dataset that a spatial run applies to and that
   has fewer than two, naming the dataset and the runs. (INSPECT's stub reports two, so stub runs of spatial routes
   pass.)
4. **Neighbours per section,** in each tool's own way: ResolVI through its `slice_key`, scVIVA through its
   `sample_key`, and BANKSY, which finds neighbours among all the cells it is given, by moving each section clear of
   the others first (exact: `tests/python/test_pybanksy.py`). Each summary reports `cross_slice_neighbours` (0), and
   a section too small for the neighbourhood stops the task.
5. **Every gene by default:** the spatial routes select nothing (`select: none`); ResolVI and scVIVA read the counts
   (`normalize: none`), BANKSY the log-normalised expression (`log1pnorm`). Spatial panels are chosen in advance and
   small; a runs sheet can still select.
6. **scVIVA continues scVI:** a `gex:scviva` run has the steps `scvi → scviva` (`routeModels`), so a `gex:scvi` run with
   the same steps and `scvi_*` values shares the model, whose embedding scVIVA reads as the neighbours' expression.
   Its labels are `--scviva_label_key` (default `--label_key`); cells without one form their own type,
   `unlabelled`, with a warning.
7. **ResolVI's cells without counts** (which it cannot model) are left out of training and placed at the origin, with
   a warning, as the LSI and spectral embeddings place such cells.
8. **Exposed hyperparameters,** at the tools' defaults: ResolVI's `n_neighbors` (10), `n_latent` (10), `n_hidden` (32),
   `n_layers` (2), `dropout_rate` (0.05), `dispersion` (`gene`), `gene_likelihood` (`nb`), `max_epochs` (50),
   `batch_size` (512) and `lr` (0.003), which cover tic-3970's axes; scVIVA's `k_nn` (20), `n_latent`, `n_hidden`,
   `n_layers`, `gene_likelihood` (`poisson`) and `max_epochs`; BANKSY's `lambda` (0.2, the authors' value for cell
   types), `k_geom` (15), `max_m` (1) and `n_comps` (20). `examples/runs_resolvi_grid.yml` is tic-3970's grid, 96
   runs; a preview launch plans all 96.
9. **Figures on the coordinates:** one per colour and folder, not per run, since the coordinates do not depend on the
   run: `plots/spatial/<colour>.png` (`cells.png` without colours), a panel per section, one colour scale across the
   sections. The report shows them under "Coordinates". A colour named `spatial` is refused (it would share the
   folder).
10. **Memory:** ResolVI and scVIVA share scVI's request (8 GB plus 24 bytes per stored value) and its 10000 MB GPU
    request; BANKSY asks 8 GB plus 64 bytes per stored value, a guess for its dense float64 matrices (cells × three
    times the genes, with copies), to be measured on real spatial data.
11. **Test data:** two synthetic sections (480 cells, 360 genes, three domains in bands, mirrored in the second, with
    spillover from neighbours), `spatial.h5ad` and `spatial_s2.h5ad`. They are not in iRODS yet: version 2 of the
    test data needs `tests/scripts/upload_test_data.sh v2` as `cellgeni-su`, then `tests/fetch_data.nf`'s
    `irods_root` and `tests/data/irods.csv` moved to v2.
12. **No real-data figures:** PBMC10K has no coordinates, so the method pages have no PBMC10K section. REQ-85978 is
    not spatial either: its check covers the reruns this release causes (INSPECT, the figures, the report), not the
    spatial routes.

## 0.6.0: refinements

The maintainer's list after reviewing 0.2.0–0.5.0 (2026-12-19): refine what exists before adding methods.

- **Scaling** (released in 0.5.0): a `scale` chain step for `gex:pca`, `zscore` or `robust` ((x − median) / (1.4826
  MAD), the standard deviation where the MAD is 0), across all cells or within each group of `--scale_by`; it
  replaces `pca_scale` (breaking). scanpy has no per-group or robust option: asked on scverse/scanpy#2572
  (2026-12-19), with #4502's robust flavour; the module keeps its own code until scanpy has them.
- **Normalisation** (released in 0.5.0): Pearson residuals and Shifted CLR (PFlog) as `normalize: pearson_residuals`
  and `normalize: pflog`, after a selection on the counts only (`select_on: normalized` is refused: their output is
  dense), with totals, centring and overdispersion over every gene, and `hvg_flavor: pearson_residuals`. PFlog runs
  in a scanpy 1.13.1 image of its own (Python 3.13). Their PBMC10K figures come with the docs runs.
- **Harmony only where the embedding does not model batches** (agreed 2026-12-19): `integrate: harmony` stays on
  `gex:pca`, `gex:banksy`, `atac:lsi` and `atac:spectral`, and the launch refuses it on the generative models, which
  correct for batches through their batch key (breaking).
- **A pipeline diagram** on the README and the docs home (picked 2026-12-19 from six options): one lane per route
  family, one column per kind of step, and batch correction marked before, inside or after the embedding, drawn
  by `docs/_scripts/diagram/`.
- **The report:** redesigned for three uses (choosing a run per dataset, checking that a run worked, handing results
  to a requester). Picked from mock-ups (2026-12-19): people read one dataset at a time, so there is no comparison
  across datasets. A sidebar lists the datasets and the open dataset's sections; each dataset's page recommends runs
  with their strengths and weaknesses, plots the trade-offs (bio conservation against batch correction, score
  against time), folds grids into one row of the runs table, shows UMAP and t-SNE thumbnails, compares two runs and
  lists the checks. A pooled dataset's page adds its samples: a panel per sample for the chosen run, with the share
  of each sample's neighbours from the others against full mixing. Built once t-SNE is in.
- **Docs runs:** a CPU/GPU comparison on each method page instead of separate GPU figures; the regression on totals
  and gene counts goes, the regression on the sample stays, and the scaling runs come in.
- **ATAC on the PBMC pair,** peaks called by nf-atac on the SCREEN reference as for PBMC10K, whose ATAC and multiome
  pages switch to SCREEN too.
- **A spatial dataset** for the spatial routes' pages, from a shortlist.
- **t-SNE beside UMAP** (agreed 2026-12-19), both meant to stay feasible on large datasets:
  - `--lowdim` (a list, default `umap,tsne`; `none` for neither) replaces `--umap` (breaking);
  - t-SNE reads each run's embedding with perplexity 30 (`--tsne_perplexity`), PCA initialisation, seed 4 and
    openTSNE's schedule on both engines (250 iterations at early exaggeration 12, then 500; learning rate n/12, then
    n): openTSNE 1.0.4 on the CPU (`opentsne/tsne`), cuML's TSNE on the GPU (`cuml/tsne`), by `--tsne_engine`
    (`auto`: the GPU). cuML is called directly: rapids-singlecell 0.18.1's `tl.tsne` sets no initialisation (cuML's
    is random) and leaves cuML's adaptive mode on, which retunes the perplexity for the dataset size (agreed
    2026-12-19);
  - the 90 neighbours (3 × perplexity) per cell: openTSNE's own search on the CPU, exact below 1,000 cells and Annoy
    above, so it stays fast on millions of cells; cuML's exact brute-force search on the GPU (agreed 2026-12-19);
  - outputs in `lowdim/` (the maintainer's layout): `lowdim/umap/<run>.npy` and `lowdim/tsne/<run>.npy`, with the
    listings (`umap.csv`, `tsne.csv` and their JSON) at the top of `lowdim/`, and obsm `X_umap_<run>` and
    `X_tsne_<run>` in the slim objects;
  - figures in `plots/umap/` and `plots/tsne/` (`<colour>.png` with every run side by side, `<colour>/<run>.png`);
    `plots/spatial/` stays.

## Not scheduled

**Upkeep**, to fit in between releases:

- upstream requests drafted but not sent: adata-cli `subset` keeping the names file's order (ANNDATA_INTERSECT works
  around it with anndata), and cellgeni/irods/getfile's `meta.yml`, which fails `nextflow module validate`;
- a reply drafted for pachterlab/CGCCP_2023#5, telling biVI's authors where the package is (cellgeni/biVI), to post
  once the project is finished (the maintainer's call, 2026-12-31);
- upstream requests waiting for an answer: scanpy transforms that keep sparse results lazy (scverse/scanpy#4637);
- scanpy scaling within batches (scverse/scanpy#2572: on sparse input a `mask` loop takes 17–161 s for 2–200 batches
  where one pass takes 2.5 s): a maintainer answered on 2026-12-22 (a `batch` parameter taking an `AdRef`, per-batch
  statistics placed through `out`; robust scaling is a separate issue, #4502), and a pull request is being prepared;
- a fix to choose in our bivi package: its bursty likelihood overflowing in float32 (cellgeni/biVI#1; the module
  skips those steps until a fix);
- a fix waiting upstream: snapATAC2's `select_features` keeps different tied features on AMD and Intel CPUs
  (scverse/SnapATAC2#531, another user's issue; commented on 2026-12-31 with a CPU pair and a stable-sort fix, which is
  pull request scverse/SnapATAC2#546).
  SNAPATAC2_SELECTFEATURES carries a stable copy of its ranking until a release fixes it;
- nf-test 0.9.5 parses a `stage` block but never stages it (the pipeline tests link `tests/data` themselves);
- Nextflow 26.10.8;
- CPU LSI is ARPACK-bound: 36–49 min on REQ-85978's pooled ATAC object, against 76 s on a GPU;
- `gpu`-queue host `farm-gpu0203` failed the spectral embedding in 3 of 5 runs of one input, unexplained.

**Methods without a release:**

- **RNA:** NMF and the spectral embedding (pages exist), scPoli, LIGER/iNMF, cNMF, FastMNN or Seurat RPCA (R
  images).
- **ATAC:** PoissonVI, pycisTopic, iterative LSI or spectral (nf-cluster's cluster-informed selection).
- **CITE-seq:** totalVI, with a `protein` modality.
- **Compute:** an `auto` engine chosen by data size (cells × features, read from the h5ad header); profiles for the
  GPU-only clusters.
- **Downstream:** Leiden on a chosen run (as nf-cluster does), and cellxgene-ready assembled objects.
