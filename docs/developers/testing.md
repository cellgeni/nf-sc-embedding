---
title: Testing
parent: Developers
nav_order: 3
---

# Testing
{: .no_toc }

Every change passes lint, the module tests, the Python tests and the test profiles. CI
([`.github/workflows/ci.yml`](https://github.com/cellgeni/nf-sc-embedding/blob/main/.github/workflows/ci.yml)) runs
all four with Docker on CPU.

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

## Module tests

Each module has nf-tests that snapshot its JSON summary:

```bash
nf-test test modules/cellgeni/<tool>/<step> --profile docker
```

`--profile singularity` works on an HPC compute node. nf-test process blocks are GStrings: escape run-time
interpolation (`"\${p.id}"`) in chained tests.

## Python tests

The module scripts have Python tests in `tests/python`, run inside the images they use (the images have no pytest:
install it first):

| Tests | Image |
|---|---|
| `python -m pytest tests/python` | the scanpy image |
| `python -m pytest tests/python/test_snapatac2.py` | the snapATAC2 image |
| `python -m pytest tests/python -k gpu` | the rapids-singlecell image, on a GPU node |

Tests a given image cannot run (a missing package, no GPU) are skipped.

## Test profiles

Each profile is a small synthetic run. Run them from the repository root, since their samplesheets hold paths
relative to it:

```bash
nextflow run . -profile test,docker
```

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

Add `-stub-run` to check the wiring without computing anything. Stubs still need the containers, because the
modules' version outputs run in stubs too. CI runs every profile, `test_grid` as a stub, and checks that every
dataset in `index/datasets.csv` has a row in `index/embeddings.csv` and that every matrix in `index/processed.csv`
is published (five for `test_steps`).

## Test data

`tests/data/make_test_data.py` writes every test input; its header gives the command. Test data is synthetic only:
never commit real data.

## On real data

Synthetic data does not show memory use, run time or how the embeddings look. Before a release, run a real dataset:
[`examples/`](https://github.com/cellgeni/nf-sc-embedding/tree/main/examples) has the REQ-85978 sheets used at the
end of every development phase on the Sanger farm, and [`docs/_scripts/pbmc10k/`](https://github.com/cellgeni/nf-sc-embedding/tree/main/docs/_scripts/pbmc10k)
the PBMC10K run behind this site's figures.
