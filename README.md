# nf-sc-embedding

Cell embeddings of scRNA-seq, scATAC-seq, multiome and spatial AnnData, for single samples, pooled datasets or both,
with grids of each method's parameters. Every embedding gets low-dimensional visualisations (a UMAP and a t-SNE, with
figures) and embedding metrics ([scib-metrics](https://scib-metrics.readthedocs.io/) scores when a dataset has
batches, and how far the runs' kNN graphs agree), gathered in one `report.html`. Steps that can use a GPU run on CPU or GPU, chosen per
step.

![The routes and their steps](docs/assets/pipeline.svg)

A runs sheet lists the embeddings to compute. A **route** is an embedding method (`gex:pca`, `atac:lsi`, ...), and
each of its runs chains a normalisation and a feature selection before the embedding, which the runs sheet can change,
reorder or leave out. Batch correction comes before the embedding (`regress`, or `scale` within each batch), inside it
(the generative models take the batch as a covariate) or after it (`integrate: harmony`, on PCA, BANKSY, LSI and
spectral embeddings). Runs that agree on a step share its task, so a grid computes each normalisation and selection
once.

| Modality | Routes | Default steps |
|---|---|---|
| gex | `gex:pca` | log1p(total) → highly variable genes → PCA; Pearson residuals or PFlog in place of log1p |
| gex | `gex:scvi`, `gex:scanvi` | log1p(total) → highly variable genes → scVI (→ scANVI), on those genes' counts |
| gex, splicing | `gex:bivi` | log1p(total) → highly variable genes → biVI, on those genes' unspliced and spliced counts |
| gex, spatial | `gex:resolvi`, `gex:scviva`, `gex:banksy` | every gene, with the cells' coordinates, per tissue section |
| atac | `atac:lsi`, `atac:spectral` | most accessible peaks → TF-IDF → LSI or spectral embedding |
| atac | `atac:peakvi` | most accessible peaks → PeakVI, on their counts |
| multiome | `multiome:wnn`, `multiome:mofa`, `multiome:spectral`, `multiome:multivi` | a gex run and an atac run of the same cells, embedded together |

Each dataset gets a folder with its embeddings (numpy files, and one slim AnnData), kNN graphs, UMAPs, t-SNEs, figures,
scores, trained models and the matrix each embedding read; `index/` lists them all. The pipeline serves
[nf-metacells](https://github.com/cellgeni/nf-metacells): `index/embeddings.csv` gives, for every run, a counts object
and an embedding of the same cells. It also starts from embeddings computed elsewhere (`--embeddings`) and makes their
graphs, UMAPs, t-SNEs, figures and scores.

Its modules are published in the Nextflow registry, in the `cellgeni` namespace
(`nextflow module install cellgeni/scanpy/pca`).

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
- route: gex:pca
  integrate: harmony              # Harmony on the PCA, for --batch_key
- route: gex:scvi                 # corrects for --batch_key in the model
- route: atac:lsi
```

Elsewhere, use `-profile docker`, `singularity` or `apptainer` with your own executor settings. To see it run on
synthetic data first, clone the repository, get the test data (`nextflow run tests/fetch_data.nf` on the Sanger farm,
`tests/data/make_test_data.py` elsewhere), and run `nextflow run . -profile test,docker` from its root.

[`examples/`](examples/README.md) has an example of every input file and an LSF job that runs the pipeline
([`run_pipeline.bsub`](examples/run_pipeline.bsub)), and
[Getting started](https://cellgeni.github.io/nf-sc-embedding/getting-started/) walks through a first run.
