---
title: Figures
parent: Guides
nav_order: 5
---

# Figures
{: .no_toc }

Every run gets a UMAP and a t-SNE, and figures of each. `--lowdim` chooses them: `umap,tsne` (the default), `umap`,
`tsne` or `none`. A method left out has no `lowdim/<method>/` folder, no `plots/<method>/` folder and an empty
`<method>_key` column in `index/embeddings.csv`; `--lowdim none` draws no figure at all. The kNN graphs are computed
either way (`neighbors/`).

1. TOC
{:toc}

## What is drawn

- **A UMAP per embedding task,** drawn from the embedding's kNN graph, a step of its own
  (`--neighbors_n_neighbors`, default 15, exact search, Euclidean; [Outputs](../reference/outputs.md#knn-graphs)),
  with `--umap_min_dist` (default 0.5), seeded by `--seed`. Runs that share their last task share its graph and
  UMAP.
- **A t-SNE per embedding task,** from the embedding itself, with `--tsne_perplexity` (default 30), seeded by
  `--seed` (below).
- **With two or more runs, one comparison per colour:** `plots/umap/<colour>.png` and `plots/tsne/<colour>.png`, a
  panel per run, 3 panels per row and 12 per page (`<colour>.<page>.png` beyond that).
- **Per dataset, one PNG per run and colour,** in a folder per colour: `plots/umap/<colour>/<run>.png` and
  `plots/tsne/<colour>/<run>.png`.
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
- **Without any colour** (no labels and one batch), one uncoloured figure per run is drawn, in
  `plots/<method>/cells/`.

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

## t-SNE

The t-SNE follows openTSNE's defaults on both engines, so a CPU and a GPU t-SNE of the same embedding look alike:

- **Neighbours:** 3 × perplexity per cell (90 by default), on the embedding's Euclidean distances. A dataset with
  3 × perplexity cells or fewer gets the largest perplexity it allows, (n − 1) / 3; the listing's JSON gives both.
- **Start:** the embedding's first two principal components.
- **Schedule:** 250 iterations at early exaggeration 12, with learning rate n / 12, then 500 at exaggeration 1.
- **CPU:** openTSNE, with an exact search below 1,000 cells and Annoy above, and Barnes-Hut or FFT gradients as
  openTSNE chooses. **GPU:** cuML's FFT t-SNE with an exact (brute-force) search. cuML doubles the learning rate after
  the exaggeration phase (n / 6 where openTSNE uses n): the two engines' layouts differ in detail, not in structure.

A GPU t-SNE, like a GPU UMAP, repeats only on the same GPU model, and cuML's is not bit-for-bit repeatable even there:
compare runs by the structure they show, not by coordinates.

## Arrays

The coordinates are published too: `lowdim/umap/<run>.npy` and `lowdim/tsne/<run>.npy` (cells × 2, rows in
`obs_names.txt`'s order), and `X_umap_<run>` and `X_tsne_<run>` in the dataset's slim object, so you can draw your own
figures without recomputing them ([Using the outputs](using-outputs.md)).
