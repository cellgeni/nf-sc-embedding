---
title: PCA
parent: Embedding
grand_parent: Methods
nav_order: 1
redirect_from:
  - /embedding/gex/factorization/pca/
---

# PCA
{: .no_toc }

Principal component analysis finds the $$k$$ orthogonal directions in gene space along which the cells vary most,
and gives each cell its coordinates along them. On log-normalised expression of the highly variable genes it is the
standard first embedding of scRNA-seq: the leading components hold the biological variation between cell types, and
the trailing ones mostly noise.

1. TOC
{:toc}

## At a glance

| Route | `gex:pca` = `log1pnorm` → `hvg` → `pca` (default steps) |
|---|---|
| Input | the matrix the run's steps write: by default the log-normalised expression ([log1p(total)](../normalisation/log1p.md)) of the [highly variable genes](../selection/hvg.md) |
| CPU | scanpy `pp.pca`: scikit-learn's PCA with ARPACK, the sparse matrix centred implicitly |
| GPU | rapids-singlecell `pp.pca` |
| Output | `obsm['X_pca']`, cells × `pca_n_comps`; loadings in `varm['PCs']` |
| Deterministic | yes, given the seed (ARPACK's start vector) |

## How it works

Let $$X$$ be the cells × genes matrix of log-normalised expression ($$n$$ cells, $$p$$ genes), and $$\mu$$ the
genes' means.

1. **Centre** each gene: $$\tilde X = X - \mathbf{1}\mu^\top$$. A run with a `scale` step has divided each gene
   by its standard deviation (or MAD) already, so every gene weighs the same ([Scaling](../batch-correction/scaling.md)).
2. **Truncated SVD:** $$\tilde X \approx U_k \Sigma_k V_k^\top$$, with the $$k$$ largest singular values
   $$\sigma_1 \ge \dots \ge \sigma_k$$, computed by ARPACK (Lanczos iterations) without forming
   $$\tilde X$$ densely.
3. **Embedding:** the cell scores $$U_k \Sigma_k$$ (cells × $$k$$). The loadings $$V_k$$ (genes × $$k$$) say which
   genes make each component; component $$i$$ explains a variance $$\sigma_i^2 / (n - 1)$$.

PCA maximises the variance kept: no other $$k$$-dimensional linear projection of the centred cells keeps more. That
also makes it sensitive to whatever varies most, which is why the genes are normalised, log-transformed and
selected first: without that, sequencing depth and a few highly expressed genes would make the first components.

**How many components?** The pipeline's default, 50, is generous for most tissues; the variance ratios of the
components (`uns['pca']` in the step's output) fall off after the biological signal ends. A grid on `pca_n_comps`
shows how the UMAP and the scib scores depend on it.

**Scaling.** Without scaling (the default), highly variable genes with a large variance weigh more. Scaling gives every gene unit variance, which lifts lowly expressed genes and their noise. It is a step of its own, `scale` ([Scaling](../batch-correction/scaling.md)), which can also scale within each sample.

## In the pipeline

| Parameter | Default | |
|---|---|---|
| `pca_n_comps` | 50 | components; capped at one less than the number of cells or genes |
| `seed` | 4 | ARPACK's start vector |
| `pca_engine` | `auto` (CPU) | `cpu` or `gpu` |
| `gex_counts_key` | `X` | where the counts are, read when no step before normalises |

The normalisation's and the selection's parameters (`log1pnorm_target_sum`, `hvg_flavor`, `hvg_n_top_genes`,
`hvg_batch_key`) are part of the run: see [log1p(total)](../normalisation/log1p.md) and
[Highly variable genes](../selection/hvg.md). With `normalize: none` PCA reads the counts, and with
`select: none` every gene.

- **On the GPU,** genes with no stored value are left out of the PCA (rapids-singlecell refuses them) and get zero
  loadings. They add nothing to the components, so the embedding is the same.
- **Sign:** the sign of each component is arbitrary, and may differ between engines and versions; distances between
  cells do not depend on it.

## On PBMC10K

The `pca` run at the defaults: 5,000 highly variable genes (seurat flavour), 50 components.

{% include pbmc10k.md modality="gex" runs="pca" %}

B cells (memory and naive), the myeloid cells (classical and non-classical monocytes, DC2), the few plasma cells
and the pDCs form groups of their own, and the NK cells one next to the T cells. The T-cell subsets (naive and
memory, helper and cytotoxic, MAIT, regulatory) make one continuous group, with the naive cytotoxic and MAIT cells
at its edges: their expression differs in a few genes. A smaller group of classical monocytes lies apart from the
main one, next to the non-classical monocytes.

## References

- Pearson 1901, On lines and planes of closest fit to systems of points in space, *Philosophical Magazine* 2:559,
  [doi:10.1080/14786440109462720](https://doi.org/10.1080/14786440109462720).
- Hotelling 1933, Analysis of a complex of statistical variables into principal components, *Journal of Educational
  Psychology* 24:417, [doi:10.1037/h0071325](https://doi.org/10.1037/h0071325).
- Wolf, Angerer & Theis 2018, SCANPY: large-scale single-cell gene expression data analysis, *Genome Biology* 19:15,
  [doi:10.1186/s13059-017-1382-0](https://doi.org/10.1186/s13059-017-1382-0).
- Luecken & Theis 2019, Current best practices in single-cell RNA-seq analysis: a tutorial, *Molecular Systems
  Biology* 15:e8746, [doi:10.15252/msb.20188746](https://doi.org/10.15252/msb.20188746).
- Lehoucq, Sorensen & Yang 1998, *ARPACK Users' Guide*, SIAM,
  [doi:10.1137/1.9780898719628](https://doi.org/10.1137/1.9780898719628).
- Source: [`scanpy_pca.py`](https://github.com/cellgeni/nf-sc-embedding/blob/main/modules/cellgeni/scanpy/pca/resources/usr/bin/scanpy_pca.py)
  (CPU), [`rapidssinglecell_pca.py`](https://github.com/cellgeni/nf-sc-embedding/blob/main/modules/cellgeni/rapidssinglecell/pca/resources/usr/bin/rapidssinglecell_pca.py)
  (GPU); [rapids-singlecell](https://github.com/scverse/rapids_singlecell).
