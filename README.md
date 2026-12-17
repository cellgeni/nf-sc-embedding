# nf-sc-embedding

Cell embeddings of scRNA-seq, scATAC-seq and multiome AnnData, for single samples or pooled datasets, with
hyperparameter grids, UMAP figures and [scib-metrics](https://scib-metrics.readthedocs.io/) scores. Every
GPU-capable step runs on CPU or GPU, chosen per step.

It serves [nf-metacells](https://github.com/cellgeni/nf-metacells): `index/embeddings.csv` gives, for every run, a
counts object and an embedding of the same cells.

| Modality | Routes | Planned |
|---|---|---|
| gex | `pca` (normalise → log1p → highly variable genes → PCA) | NMF, spectral, scVI, Harmony, residual regression |
| atac | `lsi` (feature selection → TF-IDF → SVD), `spectral` (feature selection → spectral embedding) | |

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
synthetic data first, clone the repository and run `nextflow run . -profile test,docker` from its root.

[`examples/`](examples/README.md) has an example of every input file, and
[Getting started](https://cellgeni.github.io/nf-sc-embedding/getting-started/) walks through a first run.
