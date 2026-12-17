---
title: gex normalisation
parent: Normalisation
nav_order: 1
has_children: true
---

# gex normalisation

Every RNA step reads whole-number counts from `--gex_counts_key` (`X`, `layers/<name>` or `raw/X`), and the
normalisation and selection steps refuse values that are not: log-normalised data given as counts would be
normalised twice. The genes are chosen by a step of their own ([Highly variable genes](../../selection/gex/hvg.md)).

| Method | Transformation | Genes | Status |
|---|---|---|---|
| [log1p(total)](log1p.md) | $$\log(1 + s \, x / t)$$ | [highly variable genes](../../selection/gex/hvg.md), before or after | `normalize: log1pnorm`, default of `gex:pca` |
| [CLR](clr.md) | $$\log$$ of counts over their geometric mean per cell | | planned |
| [Pearson residuals](pearson.md) | $$(x - \mu)/\sqrt{\mu + \mu^2/\theta}$$ | genes with the largest residual variance | planned |
