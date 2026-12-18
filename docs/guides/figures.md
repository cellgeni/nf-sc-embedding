---
title: Figures
parent: Guides
nav_order: 5
---

# Figures
{: .no_toc }

With `--umap` (on by default), every run gets a UMAP and figures. With `--umap false`, the pipeline computes neither:
no `umap/` folder, no `plots/` folder, and an empty `umap_key` column in `index/embeddings.csv`. The kNN graphs are
computed either way (`neighbors/`).

1. TOC
{:toc}

## What is drawn

- **A UMAP per embedding task,** drawn from the embedding's kNN graph, a step of its own
  (`--neighbors_n_neighbors`, default 15, exact search, Euclidean; [Outputs](../reference/outputs.md#knn-graphs)),
  with `--umap_min_dist` (default 0.5), seeded by `--seed`. Runs that share their last task share its graph and
  UMAP.
- **With two or more runs, one comparison per colour:** `plots/<colour>.png`, a panel per run, 3 panels per row and
  12 per page (`<colour>.<page>.png` beyond that).
- **Per dataset, one PNG per run and colour,** in a folder per colour: `plots/<colour>/<run>.png`.
- **A multiome dataset's shared cells** have one set of figures for the runs of both modalities, coloured from the
  RNA object: its obs columns, and its genes on the ATAC runs' panels too.

![A run's figure: the PCA of PBMC10K coloured by cell type]({{ '/assets/pbmc10k/gex.pca.png' | relative_url }})

## Colours

The default colours are the batch column (`--batch_key`, when the dataset has two or more batches) and the labels
(`--label_key`, default `celltype`). `--plot_color_by` replaces them with a comma-separated list of obs columns and
genes, as scanpy's `color` argument:

```bash
--plot_color_by 'celltype,sample,n_counts,CD3E,ENSG00000105369'
```

- **Genes** are given by var name (the gene id) or by symbol (`var['gene_symbols']`), and drawn as log-normalised
  expression, computed for those genes alone from the counts.
- **A key a dataset lacks** is skipped with a warning; the other colours are drawn. An ATAC dataset has no gene
  symbols, so give it obs columns.
- **Without any colour** (no labels and one batch), one uncoloured figure per run is drawn.

## Resolution and style

`--plot_dpi` (default 150) sets the PNGs' resolution. Other options of the figure step go through its `ext.args`
in a config file. They replace the pipeline's arguments for that step, so repeat the colours and resolution:

```groovy
// figures.config, given with -c figures.config
process {
    withName: '.*:SCANPY_PLOTEMBEDDING' {
        ext.args = "--color 'celltype,sample' --dpi 300 --point-size 4 --ncols 4 --max-panels 16"
    }
}
```

| Option | Default | |
|---|---|---|
| `--point-size` | scanpy's, from the cell count | marker size |
| `--ncols` | 3 | panels per row of a comparison figure |
| `--max-panels` | 12 | panels per comparison page |

## UMAP arrays

The UMAP coordinates are published too: `umap/<run>.npy` (cells × 2, rows in `embeddings/obs_names.txt`'s order) and
`X_umap_<run>` in the dataset's slim object, so you can draw your own figures without recomputing them
([Using the outputs](using-outputs.md)).
