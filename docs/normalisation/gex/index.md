---
title: gex normalisation
parent: Normalisation
nav_order: 1
has_children: true
---

# gex normalisation

Every RNA route reads whole-number counts from `--gex_counts_key` (`X`, `layers/<name>` or `raw/X`) and refuses values
that are not: log-normalised data given as counts would be normalised twice. What follows depends on the route.

| Method | Transformation | Genes | Status |
|---|---|---|---|
| [log1p(total)](log1p.md) | $$\log(1 + s \, x / t)$$ | highly variable genes: seurat, cell_ranger, seurat_v3 | in `gex:pca` |
| [CLR](clr.md) | $$\log$$ of counts over their geometric mean per cell | | planned |
| [Pearson residuals](pearson.md) | $$(x - \mu)/\sqrt{\mu + \mu^2/\theta}$$ | genes with the largest residual variance | planned |
