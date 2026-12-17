# nf-sc-embedding outputs

Everything goes under `--outdir` (default `results`). A dataset is named `<name>.<modality>`, for example
`S1.rna` or `atlas.atac`. A run is named after its runs-sheet entry (or route), with `-NN` for grid points.

```
results/
  datasets.csv      one row per dataset
  runs.csv          one row per run name: route, steps and every resolved parameter
  embeddings.csv    one row per run on a dataset: the embedding and the counts object it was computed from
  scib.csv          one row per dataset with scib scores
  assembled.csv     one row per assembled object (unless --assemble false)
  <dataset>/
    <dataset>.h5ad                  the dataset object: pooled, split, converted, or the input as it is (an
                                    input .zarr store keeps its extension)
    <dataset>.inspect.json          cells, features, batch and label counts
    embeddings/<run>.h5ad           slim embedding
    embeddings/<run>.json           the step summary: dimensions, parameters, device, versions, runtime
    umap/<run>.h5ad                 slim UMAP (--plot)
    plots/<run>.<colour>.png        one UMAP per run and colour (--plot)
    plots/compare.<colour>[.<page>].png   every run of the dataset side by side (--plot, two or more runs)
    scib/runs/<run>.csv             scores of one run (--scib): those of its embedding task, scored once for
                                    every run that shares it, so the run column holds the task id
    scib/<dataset>.scib.csv         every run's scores, with Bio conservation, Batch correction and Total
    scib/<dataset>.scib.svg         scib-metrics' results table
    <dataset>.assembled.h5ad        unless --assemble false: the dataset object plus every run's embedding (obsm
                                    X_<run>) and UMAP (obsm X_umap_<run>)
  pipeline_info/                    versions.csv, execution report, timeline, trace, DAG
```

## Slim objects

An embedding file is an AnnData object with the cell names and one `obsm` entry, `X_pca`, `X_lsi` or
`X_spectral` (`key` in `embeddings.csv`), and no count matrix. PCA files also hold the genes it used and
`varm['PCs']`. A spectral embedding puts cells similar to no other cell (most have no counts in the selected peaks)
at the origin; its summary counts them (`n_isolated`). Read the embedding with:

```python
import anndata as ad
emb = ad.read_h5ad("results/atlas.rna/embeddings/pca.h5ad")
emb.obsm["X_pca"]          # cells x components, indexed by emb.obs_names
```

Cell names are the dataset's own: barcodes are made unique once, at ingest (`--barcode_delimiter`), so every file
of a dataset, and every dataset holding the same sample, refers to the same names. Match by name, never by row
position.

## Index files

| File | Columns |
|---|---|
| `datasets.csv` | id, name, modality, samples (`;`-separated), n_obs, n_batches, adata (the published object), summary |
| `embeddings.csv` | id, run, dataset, modality, route, key, embedding, summary, adata (the dataset's counts object) |
| `runs.csv` | run, route, datasets (filter), steps, then one column per parameter |
| `scib.csv` | id, dataset, table, figure |
| `assembled.csv` | id, dataset, assembled |

`embeddings.csv` filtered to one run is what nf-metacells needs: the counts object (`adata`) and an embedding of the
same cells (`embedding`, `key`). A pooled dataset's embedding is one object, assumed integrated; it is never split
per sample.
