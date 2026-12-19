---
title: Quickstart
nav_order: 2
---

# Quickstart
{: .no_toc }

Two runs to see the pipeline work before you prepare your own data: a test profile on synthetic data (a few
minutes), then PBMC10K, the public multiome dataset behind the method pages' figures (under an hour).

1. TOC
{:toc}

## A test profile

The test profiles run on small synthetic objects. Their samplesheets, in `tests/data/`, use paths relative to the
repository, so clone it and run from its root. The data files themselves are in iRODS: download them first.

```bash
git clone https://github.com/cellgeni/nf-sc-embedding.git
cd nf-sc-embedding
module load cellgen/nextflow/26.10.7
nextflow run tests/fetch_data.nf
nextflow run . -profile test,sanger
```

`test` embeds two RNA samples on their own and pooled. Off the Sanger farm, write the data with
`tests/data/make_test_data.py` (its header gives the command) and use `-profile test,docker` (or `singularity`,
`apptainer`). The results are in `results/`:

```
results/
  runs.csv        what each run name stands for: its route, steps and parameters
  index/          datasets.csv  embeddings.csv
  all/            the two samples pooled: counts object, embeddings, UMAPs and figures
  samples/S1/     each sample on its own, the same files
  samples/S2/
```

Other profiles show other inputs: `test_atac` (LSI and spectral), `test_paired` (RNA and ATAC of one sample, with
cell metadata, on the cells they share), `test_multiome` (pooled and single multiome samples, a sample with RNA only,
and `--multiome_mode all`), `test_10x` (10x `.h5` and mtx inputs), `test_split` (one object split by an obs column),
`test_grid` (a grid and a dataset filter), `test_scib` (scib scores of the pooled dataset), `test_embeddings`
(starting from existing embeddings), `test_steps` (normalisation and feature selection in every order),
`test_integrate` (Harmony and a residual regression), `test_models` (scVI, scANVI, PeakVI and MultiVI) and
`test_spatial` (ResolVI, scVIVA and BANKSY on two tissue sections).

## PBMC10K

10x Genomics' "10k Human PBMCs, Multiome v1.0, Chromium X" (Cell Ranger ARC 2.0.0): one `.h5` file with the RNA
counts and the ATAC peak counts of the same cells. The method pages' figures come from this run.

**1. Download the filtered matrix**, and optionally a table of cell types:

```bash
wget https://cf.10xgenomics.com/samples/cell-arc/2.0.0/10k_PBMC_Multiome_nextgem_Chromium_X/10k_PBMC_Multiome_nextgem_Chromium_X_filtered_feature_bc_matrix.h5
```

The figures are coloured by [CellTypist](https://www.celltypist.org/) labels: model `Immune_All_Low`, with majority
voting over Leiden clusters, predicted from the log-normalised RNA counts. Any CSV with a `barcode` column and a
`celltype` column works; without one, leave the `metadata` column empty and the figures show the cells in one
colour.

**2. Write a samplesheet and a runs sheet.** The same file goes in both modality columns: the pipeline reads the gene
counts for `gex` and the peak counts for `atac`.

```
id,gex,atac,metadata
pbmc10k,10k_PBMC_Multiome_nextgem_Chromium_X_filtered_feature_bc_matrix.h5,10k_PBMC_Multiome_nextgem_Chromium_X_filtered_feature_bc_matrix.h5,celltypes.csv
```

```yaml
- route: gex:pca                 # PCA of the 5,000 most variable genes (seurat flavour)
- route: gex:pca
  name: pca_seurat_v3            # the same, genes chosen on the counts
  hvg_flavor: seurat_v3
- route: atac:lsi                # LSI of the 100,000 most accessible peaks
- route: atac:spectral           # spectral embedding of the same peaks' TF-IDF
```

**3. Run it:**

```bash
nextflow run cellgeni/nf-sc-embedding -profile sanger \
    --input samplesheet.csv --runs runs.yml --engine cpu --plot_color_by celltype --outdir results
```

The sample has both modalities, so by default both are embedded on the cells they share (here every cell: one `.h5`
file gives both), and their runs sit side by side in the sample's folder:

```
results/
  pbmc10k/
    pbmc10k.shared.gex.h5ad        the RNA counts, with every RNA run's embedding, UMAP and t-SNE
    pbmc10k.shared.atac.h5ad       the ATAC counts of the same cells, with every ATAC run's
    obs_names.txt                  the cells, in the row order of every array below
    embeddings/embeddings.csv, runs/pca.npy, runs/pca_seurat_v3.npy, runs/lsi.npy, ...
    processed/processed.csv, tasks/hvg-01.h5ad, tasks/hvg-02.h5ad, tasks/tfidf.h5ad   the matrix each embedding read
    neighbors/connectivities/pca.npz, distances/pca.npz, ...   the kNN graphs
    lowdim/umap/pca.npy, umap/pca_seurat_v3.npy, ..., tsne/pca.npy, ...   the UMAPs and t-SNEs
    plots/umap/celltype.png         every run side by side on its UMAP, coloured by cell type (plots/tsne/ alike)
    plots/umap/celltype/pca.png, lsi.png, ...   one figure per run
  index/embeddings.csv             one row per embedding, with the paths of its files
```

{% assign pca = site.data.pbmc10k.gex.pca %}
{% if pca %}
![UMAP of the PCA of PBMC10K, coloured by CellTypist label]({{ pca.figure | relative_url }})

The `pca` run: {{ pca.n_obs }} cells, {{ pca.n_dims }} principal components in {{ pca.runtime_s }} s on the
{{ pca.device | upcase }}.
{% endif %}

`docs/_scripts/pbmc10k/` in the repository holds the exact samplesheet, runs sheet and config of the figures' run,
which embeds each modality on its own cells (`--multiome_mode independent`): the method pages compare the runs of one
modality.
Next: [Getting started](getting-started.md) for your own data.
