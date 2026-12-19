---
title: Spatial embedding
parent: Methods
nav_order: 6
has_children: true
---

# Spatial embedding
{: .no_toc }

Spatial transcriptomics measures each cell's expression where the cell sits in a tissue section, so a cell comes with
coordinates as well as counts. A spatial embedding uses them: it corrects counts that segmentation gave the wrong
cell, or places each cell by its neighbourhood as well as by its own expression, so that cells of one type in
different tissue niches can stand apart.

| Method | What it adds to the cell's expression | Reads | Route | Status |
|---|---|---|---|---|
| [ResolVI](resolvi.md) | a model of counts its neighbours and the background leaked into it | counts, coordinates | `gex:resolvi` | in the pipeline (0.5.0) |
| [scVIVA](scviva.md) | its niche: the cell types around it and their expression | counts, coordinates, labels, a scVI run | `gex:scviva` | in the pipeline (0.5.0) |
| [BANKSY](banksy.md) | its neighbours' mean expression and its gradient | log-normalised expression, coordinates | `gex:banksy` | in the pipeline (0.5.0) |

1. TOC
{:toc}

## Coordinates and sections

The routes read two things the other routes do not:

- **coordinates:** `obsm[--spatial_key]` (default `spatial`, the key Squidpy and most readers write), whose first two
  columns are x and y;
- **sections:** the obs column `--slice_key` (default `sample`). Each section of a pooled dataset has its own
  coordinate frame, often the same range of numbers, so a neighbour search across sections would join cells that
  were never near each other. Every spatial method finds a cell's neighbours within its section only, and its summary
  counts the neighbours that cross sections (`cross_slice_neighbours`, always 0). Pooling adds the column with the
  samplesheet ids, as it adds `--batch_key`; a dataset without it is one section.

A dataset that a spatial run applies to must have coordinates: the launch stops after the datasets are inspected, before
any run starts, naming the dataset and the runs that read them. The runs sheet's `datasets` patterns keep a spatial
run off the datasets without coordinates.

```yaml
- route: gex:pca
- route: gex:scvi             # scviva continues its model
  normalize: none
  select: none
- route: gex:scviva
  normalize: none
  select: none
- route: gex:resolvi
- route: gex:banksy
  datasets: ['tissue*']       # only the datasets whose name starts with tissue
```

## Features

Spatial panels are small, a few hundred to a few thousand genes chosen in advance, so the spatial routes read every
gene by default (`select: none`): ResolVI and scVIVA the counts, BANKSY the log-normalised expression. The runs sheet's
`select` and `normalize` change that per run, as for any route ([Feature selection](../selection/index.md)).

## Figures on the coordinates

Unless `--lowdim none`, every folder whose dataset has coordinates also gets figures of its cells at their coordinates, one per
colour of `--plot_color_by` (`plots/spatial/<colour>.png`, `cells.png` without colours), with a panel per section.
They do not depend on the runs, and the HTML report shows them under "Coordinates", above the UMAPs and t-SNEs
([Outputs](../../reference/outputs.md#a-datasets-folder)).

## References

- Palla et al. 2022, Squidpy: a scalable framework for spatial omics analysis, *Nature Methods* 19:171,
  [doi:10.1038/s41592-021-01358-2](https://doi.org/10.1038/s41592-021-01358-2).
