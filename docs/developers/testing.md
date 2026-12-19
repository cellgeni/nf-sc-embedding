---
title: Testing
parent: Developers
nav_order: 3
---

# Testing
{: .no_toc }

Every change passes lint, the module tests, the pipeline tests and the Python tests. They run in two places:

| Where | What |
|---|---|
| GitHub ([`.github/workflows/ci.yml`](https://github.com/cellgeni/nf-sc-embedding/blob/main/.github/workflows/ci.yml)), on every push to `dev` and `main` | Lint, module specs, and the Python tests in the scanpy and snapATAC2 images |
| The Sanger farm, with [`tests/scripts/run_tests.sh`](https://github.com/cellgeni/nf-sc-embedding/blob/main/tests/scripts/run_tests.sh) | The module nf-tests on CPU and GPU, one pipeline test per test profile (and one on a GPU), and every Python test, including those that need scib-metrics or a GPU |

1. TOC
{:toc}

## Lint

```bash
nextflow lint -o concise .
```

It must report 0 errors. A few warnings are expected, each explained where it occurs: `collectFile` and `toList`
with static typing in `main.nf`, the right-wins join in ingest, and `projectDir` in `docker/wave/main.nf`. Module
specs are checked with:

```bash
nextflow module validate modules/cellgeni/<tool>/<step>
```

CI validates the repository's own modules. A module installed from the registry (`nextflow module install`; it has
a `.module-info` file), such as `irods/getfile`, is validated where it is made.

## Test data

The test inputs are small synthetic objects. The data files are kept in iRODS, at
`/archive/cellgeni/tests/nf-sc-embedding/v1/`. The sheets that name them are in git, in `tests/data/`: samplesheets,
runs sheets and an embeddings sheet. They hold paths relative to the repository root. On the Sanger farm, download
the data into `tests/data/` from the repository root:

```bash
nextflow run tests/fetch_data.nf
```

It downloads each file listed in `tests/data/irods.csv` with
[`cellgeni/irods/getfile`](https://registry.nextflow.io/modules/cellgeni/irods/getfile), which checks it against the
MD5 that iRODS stores. Elsewhere, `tests/data/make_test_data.py` writes the same datasets; its header gives the
command. Library versions can change the bytes it writes, so the module snapshots match only the iRODS copy.

A published version never changes. To change the test data, regenerate it with `make_test_data.py`. Then upload it
as the next version, as an iRODS account that may write to `/archive/cellgeni/tests` (`cellgeni-su`):

```bash
tests/scripts/upload_test_data.sh v2
```

The script writes a new `tests/data/irods.csv`. Commit it together with the new `--irods_root` default in
`tests/fetch_data.nf` and the snapshots that change with the data.

Test data is synthetic only: never commit or upload real data.

## On the farm

From the repository root:

```bash
tests/scripts/run_tests.sh
```

It submits LSF jobs, each from a `.bsub` file in `tests/scripts/` that also runs on its own:

| Job | File | What it runs |
|---|---|---|
| fetch | `fetch_data.bsub` | `tests/fetch_data.nf`, unless every file is already in `tests/data/` with its MD5 |
| CPU shards (6), after the fetch | `run_tests.bsub` | Every module's `main.nf.test` and the pipeline tests, split with nf-test's `--shard`; 4 CPUs and 16 GB each |
| GPU, after the fetch | `run_gpu_tests.bsub` | The `gpu.nf.test` files, and `tests/python -k gpu` in the rapids-singlecell image |
| pytest | `run_pytest.bsub` | `tests/python` in the scanpy, snapATAC2 and scib-metrics images |
| summary, when they have all ended | `summary.py` | A line per JUnit report in `tests/logs/<date-time>/summary.txt` |

The logs and JUnit reports of a run go to `tests/logs/<date-time>/`. The environment changes a run:

| Variable | Default | Effect |
|---|---|---|
| `SHARDS` | 6 | The number of CPU jobs |
| `GPU_QUEUE` | `cub22-inference` | The GPU job's queue: `gpu`, `tiger22-inference` or `cub22-inference` |
| `COSTCODE` | `s4690` | The cost code that `tiger22-inference` and `cub22-inference` need; the `gpu` queue takes none |
| `UPDATE` | | `1`: update the snapshots, and copy those that changed back into the repository |
| `TESTS` | | Test files to run instead of the job's tag (each `.bsub` alone); with `run_gpu_tests.bsub`, the Python tests are left out |

Each nf-test job runs in its own copy of the repository, in `.nf-test-shards/`. On exit, nf-test deletes the
scripts of every test it parsed, including those another job is about to run. It also finds no tests under a linked
folder. Its tasks run inside the job, on the job's CPUs (`tests/nextflow.config`). With `UPDATE=1`, a job copies
back only the snapshot entries it wrote, by their timestamps (`tests/scripts/merge_snapshots.py`): the pipeline
tests share one snapshot file, and the shards run them at the same time.

A single job, for example the tests of one module, or the GPU tests on another queue:

```bash
bsub -env "all, N=1, TESTS=modules/cellgeni/scanpy/pca/tests/main.nf.test" < tests/scripts/run_tests.bsub
bsub -q tiger22-inference -G s4690 < tests/scripts/run_gpu_tests.bsub
bsub -q cub22-inference -G s4690 -env "all, TESTS=tests/gpu.nf.test" < tests/scripts/run_gpu_tests.bsub
```

## Module tests

Each module has nf-tests in `tests/main.nf.test`, tagged `modules`, that snapshot its JSON summary. Their process
blocks are GStrings, so escape run-time interpolation (`"\${p.id}"`) in chained tests. Off the farm, a module's
tests run with Docker:

```bash
nf-test test modules/cellgeni/<tool>/<step>/tests/main.nf.test --profile docker
```

The GPU modules (`rapidssinglecell/pca`, `neighbors` and `umap`, `cupy/lsi` and `spectral`) have only
`tests/gpu.nf.test`, tagged `gpu`, and `scibmetrics/benchmark` has one next to its `main.nf.test`, whose record sets
`engine: 'gpu'`. nf-test passes the pipeline's `nextflow.config` too, so `conf/base.config` gives these tasks `--nv`.
A GPU test asserts that the summary says `gpu` and that its engine-independent fields match the snapshot of the CPU
module's test (`../../<tool>/<step>/tests/main.nf.test.snap`). nf-test cannot leave out a tag, so the GPU tests live
in their own files and carry no `modules` tag.

## Pipeline tests

`tests/main.nf.test` runs each test profile, tagged `pipeline`. Each test asserts that:

- the run succeeds;
- [`tests/scripts/check_outputs.py`](https://github.com/cellgeni/nf-sc-embedding/blob/main/tests/scripts/check_outputs.py)
  passes. It checks the output contract: the layout of each folder, the listings and the arrays they describe, the
  index files and `runs.csv`. It also runs on a real run's results;
- the list of published files, and every dataset's folder and number of cells, match the snapshot, so a change to
  the layout shows in the snapshot's diff.

nf-test launches Nextflow in each test's own folder, not the repository root, and the sheets' paths are relative to
the repository root. So each test links `tests/data` into its folder first (`Inputs.link(baseDir, launchDir)`, in
`tests/lib/`): nf-test 0.9.5 reads a `stage` block but stages nothing.

`tests/gpu.nf.test` runs `test_multiome`, `test_integrate`, `test_models` and `test_spatial` with `--engine gpu`, so the GPU path is
tested end to end: every embedding is on the GPU, scib-metrics runs on jax, the models train on CUDA, and the folders
and cells are the same as on CPU.

| Profile | What it covers |
|---|---|
| `test` | Two RNA samples, each on its own and pooled; renamed barcodes (they share 50); PCA, UMAP and figures coloured by obs columns and a gene |
| `test_atac` | One ATAC sample with 20 all-zero peaks: LSI and the spectral embedding |
| `test_paired` | One RNA+ATAC sample with a metadata CSV: PCA and LSI |
| `test_10x` | A multiome `.h5` given for both modalities, and an mtx folder |
| `test_split` | One object cut into a dataset per value of an obs column |
| `test_grid` | A 2 × 2 PCA grid, and a run on the pooled dataset only |
| `test_scib` | The grid with scib-metrics: the pooled dataset is scored, the single samples are not |
| `test_embeddings` | Starting from existing embeddings (an `.h5ad` and a `.zarr` store), scored against a baseline from the counts |
| `test_steps` | One RNA+ATAC sample with runs that place the normalisation and the selection in every way the runs sheet allows (two as grid axes): five processed matrices, and tasks shared between runs |
| `test_multiome` | Multiome datasets with `--multiome_mode all` and scib-metrics: shared-cell folders, a sample with RNA only, a pooled dataset whose ATAC lists its cells in another order; the three classic multiome routes |
| `test_integrate` | Harmony on PCA and LSI and a residual regression, on the multiome samplesheet, scored |
| `test_models` | scVI, scANVI (sharing scVI's model), PeakVI and MultiVI on a pooled multiome dataset, a few epochs each, scored; their models in `models/tasks/` |
| `test_spatial` | Two synthetic tissue sections (domains in mirrored bands), one alone and both pooled: PCA, scVI, ResolVI, scVIVA (sharing scVI's model) and BANKSY on every gene, scored; figures on the coordinates. A second test runs the same runs on objects without coordinates and expects the launch to stop |

A profile also runs on its own, from the repository root:

```bash
nextflow run . -profile test,sanger
```

Add `-stub-run` to check the wiring without computing anything. Stubs still need the containers, because the
modules' version outputs run in stubs too.

## Python tests

The module scripts have Python tests in `tests/python`, run inside the images the scripts run in. The images have
no pytest; `tests/scripts/pytest_in.sh` puts a copy on `PYTHONPATH`.

| Tests | Image | Where |
|---|---|---|
| `tests/python` | scanpy | GitHub and the farm |
| `tests/python/test_snapatac2.py` | snapATAC2 | GitHub and the farm |
| `tests/python/test_helpers.py -k scib` | scib-metrics | The farm |
| `tests/python -k gpu` | rapids-singlecell, on a GPU | The farm's GPU job |

Tests that an image cannot run (a missing package, no GPU) are skipped.

## On real data

Synthetic data does not show memory use, run time or how the embeddings look. Before a release, run a real dataset:
[`examples/`](https://github.com/cellgeni/nf-sc-embedding/tree/main/examples) has the REQ-85978 sheets used at the
end of every development phase on the Sanger farm, and [`docs/_scripts/pbmc10k/`](https://github.com/cellgeni/nf-sc-embedding/tree/main/docs/_scripts/pbmc10k)
the PBMC10K run behind this site's figures. Check the results with `python3 tests/scripts/check_outputs.py
<outdir>`.
