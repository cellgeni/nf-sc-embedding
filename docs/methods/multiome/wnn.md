---
title: WNN
parent: Modality integration
grand_parent: Methods
nav_order: 1
---

# Weighted nearest neighbours (WNN)
{: .no_toc }

WNN builds one neighbour graph of the cells from two embeddings of them, one per modality. For each cell it learns how
much to trust each modality, from how well that modality's neighbours predict the cell, and joins the two
modalities' similarities with those weights. A cell type that the RNA separates and the ATAC does not, or the
reverse, keeps its neighbours from the modality that separates it. It is Seurat's multimodal method; the pipeline
runs muon's implementation.

1. TOC
{:toc}

## At a glance

| Route | `multiome:wnn`, with `gex_run` and `atac_run` |
|---|---|
| Input | the two runs' embeddings (by default a PCA and an LSI), on a multiome dataset's shared cells |
| CPU | muon 0.2 `pp.neighbors`, after an exact kNN graph of each embedding (scanpy, with scikit-learn's search) |
| GPU | none |
| Output | the WNN graph, which is the run's kNN graph, and `X_<run>`, its spectral embedding (cells × `wnn_n_comps`); each cell's modality weights |

## How it works

Let $$x_i$$ and $$y_i$$ be cell $$i$$'s coordinates in the RNA and the ATAC embedding, each scaled to unit length,
and $$k$$ the number of neighbours.

1. **Each modality's neighbours.** A kNN graph of each embedding, $$N_x(i)$$ and $$N_y(i)$$; $$x_{(1)}$$ is cell
   $$i$$'s nearest RNA neighbour.
2. **Predictions.** Each cell's position is predicted from its neighbours in each modality: within the RNA, by the
   mean of its RNA neighbours' RNA coordinates, $$\hat x_i = \frac{1}{k}\sum_{j \in N_x(i)} x_j$$; across, by the
   mean of its ATAC neighbours' RNA coordinates, $$\tilde x_i = \frac{1}{k}\sum_{j \in N_y(i)} x_j$$. The same for
   the ATAC.
3. **Affinities.** Each prediction is scored by a kernel on its distance to the cell, measured from the cell's
   nearest neighbour and scaled by the cell's bandwidth $$\sigma_i^x$$, its mean distance to 20 cells that share
   its neighbours:

   $$\theta(x_i, \hat x_i) = \exp\left(-\frac{\max(\lVert x_i - \hat x_i \rVert - \lVert x_i - x_{(1)} \rVert, 0)}{\sigma_i^x - \lVert x_i - x_{(1)} \rVert}\right).$$

4. **Weights.** The ratio of the within-modality affinity to the cross-modality one,
   $$s_i^x = \theta(x_i, \hat x_i) / (\theta(x_i, \tilde x_i) + \epsilon)$$, says how much the RNA knows about
   cell $$i$$ that the ATAC does not. A softmax of the two ratios gives the weights, $$w_i^x + w_i^y = 1$$.
5. **The WNN graph.** The similarity of cells $$i$$ and $$j$$ is the weighted sum of the two modalities' kernels,

   $$\theta_{ij} = w_i^x \exp\left(-\frac{\lVert x_i - x_j \rVert}{\sigma_i^x}\right) + w_i^y \exp\left(-\frac{\lVert y_i - y_j \rVert}{\sigma_i^y}\right),$$

   computed for the 200 nearest cells in each modality, and each cell's $$k$$ neighbours are the candidates with the
   largest. Their connectivities are UMAP's fuzzy weights, as in a kNN graph.

A cell whose RNA neighbours predict it well and whose ATAC neighbours do not gets a high RNA weight, and its
neighbours in the WNN graph are mostly its RNA neighbours.

**A graph, not an embedding.** WNN's product is the graph: the neighbours, clusters and UMAP come from it. Scores and
methods that need coordinates get the graph's spectral embedding, the leading nontrivial eigenvectors of its
normalised Laplacian (as in [Spectral](../embedding/spectral.md), on the WNN graph instead of a cosine graph).

## In the pipeline

```yaml
- route: gex:pca
- route: atac:lsi
- route: multiome:wnn
  gex_run: pca
  atac_run: lsi
```

- **Its graph is the run's kNN graph.** The pipeline does not compute another one: `neighbors/connectivities/<run>.npz`
  and `distances/<run>.npz` are WNN's graph, with `--neighbors_n_neighbors` neighbours per cell (the same $$k$$ in
  each modality's graph and in WNN's), and the UMAP is drawn from it. As for the other runs, a cell is not its own
  neighbour in either matrix.
- **Its embedding,** `X_<run>`, is the WNN graph's spectral embedding (scikit-learn's `spectral_embedding`,
  `wnn_n_comps` dimensions, seeded by `seed`): the matrix scib scores and the one `embeddings/runs/<run>.npy` holds.
  scib computes its own neighbours from it, so its scores describe that embedding, not the WNN graph itself.
- **The modality weights** are in the step's output (`gex_weight`, `atac_weight` per cell) and their means in its
  summary (`mean_weight`).
- **Inputs:** the two runs' final embeddings, after their integration step when they have one (`integrate: harmony`).
  Any gex and atac route can feed it: `atac_run` can be a spectral run. Each is scaled to unit length per cell before
  its neighbours are found, as Seurat's `FindMultiModalNeighbors` does by default (muon leaves it to the user).
- **Parameters:**

| Parameter | Default | |
|---|---|---|
| `gex_run`, `atac_run` | (required) | the runs whose embeddings it combines |
| `wnn_n_comps` | 30 | dimensions of the graph's spectral embedding |
| `seed` | 4 | the candidates' search (NN-descent) and the spectral embedding |
| `--neighbors_n_neighbors` | 15 | neighbours per cell, a pipeline parameter: the WNN graph replaces the kNN graph |

muon's other settings are its defaults: 20 neighbours for the bandwidth, 200 candidates per modality, Euclidean
distances.

## On PBMC10K

The `wnn` run, from the `pca` and `lsi` runs.

{% include pbmc10k.md modality="multiome" runs="wnn" %}

## References

- Hao et al. 2021, Integrated analysis of multimodal single-cell data, *Cell* 184:3573,
  [doi:10.1016/j.cell.2021.04.048](https://doi.org/10.1016/j.cell.2021.04.048).
- Bredikhin et al. 2022, MUON: multimodal omics analysis framework, *Genome Biology* 23:42,
  [doi:10.1186/s13059-021-02577-8](https://doi.org/10.1186/s13059-021-02577-8).
- Source: [`muon_wnn.py`](https://github.com/cellgeni/nf-sc-embedding/blob/main/modules/cellgeni/muon/wnn/resources/usr/bin/muon_wnn.py).
