# nf-sc-embedding

Cell embeddings of scRNA-seq, scATAC-seq, multiome and spatial AnnData, for single samples or pooled datasets, with
hyperparameter grids, batch correction, UMAP figures, [scib-metrics](https://scib-metrics.readthedocs.io/) scores and
an HTML report. Every GPU-capable step runs on CPU or GPU, chosen per step.

It serves [nf-metacells](https://github.com/cellgeni/nf-metacells): `index/embeddings.csv` gives, for every run, a
counts object and an embedding of the same cells.

| Modality | Routes | Planned |
|---|---|---|
| gex | `pca` (log-normalise → highly variable genes → PCA), `scvi`, `scanvi` | NMF, spectral |
| gex, spatial | `resolvi`, `scviva`, `banksy` (with the cells' coordinates, per tissue section) | |
| atac | `lsi` (most accessible peaks → TF-IDF → SVD), `spectral` (the same → spectral embedding), `peakvi` | |
| multiome | `wnn`, `mofa`, `spectral` (joint), `multivi`, from a gex run and an atac run | |

Any run's embedding can be corrected with Harmony (`integrate: harmony`), and a PCA can follow a residual
regression (`regress`).

Each run's normalisation and feature selection are steps of their own, which the runs sheet can reorder or leave
out, and the matrix each embedding read is published with it.

**Documentation: <https://cellgeni.github.io/nf-sc-embedding/>**: a quickstart, getting started, guides, how each
method works with examples on PBMC10K, and the reference. The same pages are in [`docs/`](docs/).

## Quick start

On the Sanger farm, with a samplesheet of input objects and a runs sheet of the embeddings to compute:

```bash
module load cellgen/nextflow/26.10.7
nextflow run cellgeni/nf-sc-embedding -profile sanger \
    --input samplesheet.csv --runs runs.yml --outdir results
```

```csv
id,dataset,gex,atac,metadata,split_by
S1,,/path/S1_gex.h5ad,/path/S1_atac.h5ad,,
S2,,/path/S2/filtered_feature_bc_matrix.h5,,,
S1,atlas,/path/S1_gex.h5ad,,,
S2,atlas,/path/S2/filtered_feature_bc_matrix.h5,,,
```

```yaml
- route: gex:pca
  hvg_n_top_genes: [2000, 5000]   # a list is a grid axis: two runs
- route: atac:lsi
```

Elsewhere, use `-profile docker`, `singularity` or `apptainer` with your own executor settings. To see it run on
synthetic data first, clone the repository, get the test data (`nextflow run tests/fetch_data.nf` on the Sanger farm,
`tests/data/make_test_data.py` elsewhere), and run `nextflow run . -profile test,docker` from its root.

[`examples/`](examples/README.md) has an example of every input file and an LSF job that runs the pipeline
([`run_pipeline.bsub`](examples/run_pipeline.bsub)), and
[Getting started](https://cellgeni.github.io/nf-sc-embedding/getting-started/) walks through a first run.
