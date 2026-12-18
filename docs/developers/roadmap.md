---
title: Roadmap
parent: Developers
nav_order: 4
---

# Roadmap
{: .no_toc }

The plan after release 0.1.0 (2026-12-18). The order was agreed on 2026-12-18: classic integration first, then the
report, then deep models, then publishing. No request is waiting on a particular method, so the order inside a
phase is open. The phases before this are in [Architecture](architecture.md#roadmap).

1. TOC
{:toc}

## How a phase runs

- **Numbering:** phases continue from the review's 0–15, so "phase N" names one branch's work, whichever plan it came
  from.
- **Plan first:** every choice a user sees (runs-sheet keys, defaults, output names, figure style) is put to the
  maintainer with concrete examples before any code.
- **One branch** per phase, atomic commits, merged into `dev`.
- **Checks:** the farm tests (`tests/scripts/run_tests.sh`), including GPU tests for every GPU path; a resumed run on
  REQ-85978, checked with `tests/scripts/check_outputs.py`; the method's page on the docs site.
- **Releases** when the maintainer decides: a breaking change bumps the minor version (0.1.0 to 0.2.0), anything
  else the patch. Each release gets notes on GitHub.

## Phase 16: classic integration

**Goal:** batch-corrected embeddings next to the unintegrated ones, scored by scib against the same baseline, so a
user can see what correction gains and what it costs.

**Methods** (each already has a page describing its principle, marked planned):

| Method | Where it acts | CPU | GPU | Page |
|---|---|---|---|---|
| Harmony | on the PCA (gex) or LSI (atac): moves cells within soft clusters | harmonypy | rapids-singlecell `pp.harmony_integrate` | [Harmony](../batch-correction/gex/harmony.md) |
| Residual regression | on the expression, before PCA: regresses obs covariates out of each gene | scanpy `pp.regress_out` | rapids-singlecell `pp.regress_out` | [Residual regression](../batch-correction/gex/residuals.md) |
| NMF | an embedding of its own: non-negative factors of the normalised matrix | scikit-learn | none (cuML has no NMF) | [NMF](../embedding/gex/factorization/nmf.md) |

**To settle first, with examples:**

1. **How a runs sheet asks for Harmony.** The method pages say `gex:pca+harmony`, a route suffix. The alternative is
   a step after the embedding, chosen per entry like `normalize` and `select`:

   ```yaml
   - route: gex:pca
     integrate: harmony        # or [none, harmony] as a grid axis: one run plain, one corrected
   ```

   Either way the corrected run must share its PCA or LSI task with the plain one ("compute once"). A step key fits
   the design rule that routes are principles and steps are methods, and lets later methods (scVI excepted, which
   is an embedding of its own) reuse it.
2. **How residual regression is asked for.** The page says route `gex:pca_regress` with `--regress_keys`. As a
   step, it would sit between the selection and PCA, with its covariates per entry (`regress_keys: [total_counts,
   pct_mito]`). Which covariates a user may name, and whether the batch is one of them, is part of the question.
3. **Which batch column Harmony reads:** `--batch_key` (default `sample`), which scib already reads, so one
   parameter means the batch everywhere; or a per-entry override for datasets where Harmony should correct
   something else (a chemistry, a lab).
4. **Names:** run names, obsm keys and the listing's new columns, and the new modules' names.
5. **A public multi-batch dataset for the method pages:** PBMC10K has one batch, so it cannot show a correction.

**Done when:** each method has CPU and GPU results that agree (by kNN overlap, not coordinates), module and pipeline
nf-tests (GPU included), and its page with a figure and scib scores; on REQ-85978, scib ranks the corrected runs
against the unintegrated baselines.

## Phase 17: report, and scores for one-batch datasets

**HTML report:** one page per results folder that shows, across runs, each dataset's figures, its scib table and
each run's parameters (`runs.csv`), and, if wanted, runtime and memory per task from the trace. To settle first,
with mock-ups: one report per results folder or per dataset, a self-contained HTML file or MultiQC, and what it
shows by default.

**Scores for datasets with one batch** (chosen on 2026-12-18). EVALUATE scores only datasets with two or more
batches (`n_batches > 1`), so a single sample, or a pooled dataset whose batch column has one value, gets no
scores, even with labels. A dataset with several batches already gets the label-free metrics (iLISI, kBET over all
cells, PCR comparison) when no cell has a label. To settle first, with examples on PBMC10K and REQ-85978's samples:

- **With labels:** scib's bio-conservation metrics. SCIBMETRICS_BENCHMARK already gives only those when the
  labelled cells are all in one batch; EVALUATE's filter is what leaves these datasets out.
- **Without labels**, candidates:
  - agreement between runs: the overlap of their kNN graphs, as a runs × runs table, which shows which parameters
    change the neighbourhoods and which do not;
  - neighbourhood preservation: how much of a reference's kNN graph each run keeps, against the dataset's baseline
    run or the expression it read.
- Where the scores go (the `scib/` folder or a folder of their own), their names, and whether they join the scib
  table's figure.

**Done when:** the report and the one-batch scores on the test profiles and on REQ-85978, whose single samples
then have scores.

## Phase 18: deep models

**Methods:** scVI (`gex:scvi`) and scANVI with labels, ResolVI for spatial data, PeakVI (`atac:peakvi`); MultiVI
later, with the joint multiome methods.

**What it needs:**

- an scvi-tools image (a Wave build of `docker/<image>/environment.yml`), on the GPU by default, with a small GPU
  memory request: scVI and ResolVI used 1–2 GB in tic-4101 and tic-3970;
- the counts, checked to be integers (X is never assumed to hold them), and the batch and covariate columns;
- for ResolVI, `--spatial_key` and `--slice_key`, failing early when coordinates are missing (tic-3970: one spatial
  graph spanned slides with separate coordinate frames);
- long tasks (1–20 h per run in tic-4101 and tic-3970): a time-limit kill (LSF exit 140) moves to a longer queue
  instead of asking for more memory;
- to settle first: which hyperparameters a runs sheet exposes, and whether trained models are published (their size,
  their names).

**Done when:** GPU timings on REQ-85978, and the tic-4101 grid (36 scVI configurations) and tic-3970 grid (96 ResolVI
runs) reproduce as runs sheets.

## Phase 19: publish

- **Modules:** the 19 typed modules published to the `cellgeni` registry namespace (`nextflow module publish`, with
  `NXF_REGISTRY_TOKEN`), each at its 0.x version.
- **nf-metacells** already includes `main.nf` as a git submodule (`pipelines/nf-sc-embedding`), pinned on
  2026-12-18 to `3486466`, the `dev` commit just before phase 15. What is left there is pinning a release (0.1.0 or
  later) and its own release.

**Done when:** the modules install from the registry, and nf-metacells runs on a pinned release.

## Not scheduled

**Upkeep**, to fit in between phases:

- upstream requests drafted but not sent: adata-cli `subset` keeping the names file's order (ANNDATA_INTERSECT works
  around it with anndata), scanpy transforms that do not copy the matrix, and cellgeni/irods/getfile's `meta.yml`,
  which fails `nextflow module validate`;
- nf-test 0.9.5 parses a `stage` block but never stages it (the pipeline tests link `tests/data` themselves);
- Nextflow 26.10.8;
- CPU LSI is ARPACK-bound: 36–49 min on REQ-85978's pooled ATAC object, against 76 s on a GPU;
- `gpu`-queue host `farm-gpu0203` failed the spectral embedding in 3 of 5 runs of one input, unexplained.

**Methods after phase 19:**

- **Normalisation:** CLR and Pearson residuals (gex), which have planned pages.
- **RNA:** the spectral embedding (planned page), scPoli, Scanorama, LIGER/iNMF, cNMF, foundation-model embeddings
  (scGPT, Geneformer, UCE), FastMNN or Seurat RPCA (R images).
- **ATAC:** PoissonVI, pycisTopic, iterative LSI or spectral (nf-cluster's cluster-informed selection).
- **Multiome:** WNN (muon on CPU, `rsc.pp.wnn` on GPU), MultiVI, MOFA+, snapATAC2 `multi_spectral`, and `.h5mu`
  output, on the shared-cell folders, which already hold both modalities on the same cells in the same order.
- **CITE-seq:** totalVI, with a `protein` modality.
- **Compute:** an `auto` engine chosen by data size (cells × features, read from the h5ad header); profiles for the
  GPU-only clusters.
- **Downstream:** Leiden on a chosen run (as nf-cluster does), and cellxgene-ready assembled objects.
