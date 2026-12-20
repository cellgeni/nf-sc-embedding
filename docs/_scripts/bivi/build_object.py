"""One sample's counts object for biVI: Cell Ranger ARC's gene-expression counts in X (its filtered cells, genes named
by gene id, symbols in var['gene_symbols']), and STARsolo's Velocyto counts of the same cells and genes in layers
spliced, unspliced and ambiguous (int32 CSR). Velocyto's raw matrices are read, so every Cell Ranger cell is found
whether or not STARsolo called it a cell; a Cell Ranger barcode is STARsolo's with -1. Both used the 2020-A
annotation (GENCODE v32), so every gene is checked to be in both.

    python3 -I build_object.py <filtered_feature_bc_matrix.h5> <STARsolo Velocyto/raw folder> <out.h5ad>

Prints a JSON summary: cells, genes, the share of each layer's counts, and how Cell Ranger's counts per cell compare
with the sum of the layers (Pearson r of their logs).
"""

import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
import scanpy as sc


def main(h5, velocyto, out):
    velocyto = Path(velocyto)
    counts = sc.read_10x_h5(h5, gex_only=True)
    counts.var["gene_symbols"] = counts.var_names.astype(str)
    counts.var_names = counts.var["gene_ids"].astype(str).to_numpy()
    counts.var = counts.var[["gene_symbols", "feature_types"]]
    if not counts.var_names.is_unique or not counts.obs_names.is_unique:
        raise SystemExit("duplicate gene ids or barcodes in the Cell Ranger object")

    features = pd.read_csv(velocyto / "features.tsv.gz", sep="\t", header=None)
    barcodes = pd.read_csv(velocyto / "barcodes.tsv.gz", sep="\t", header=None)[0].astype(str)
    gene_index = pd.Index(features[0].astype(str))
    cell_index = pd.Index(barcodes + "-1")
    genes = gene_index.get_indexer(counts.var_names)
    cells = cell_index.get_indexer(counts.obs_names)
    if (genes < 0).any():
        raise SystemExit(f"{int((genes < 0).sum())} Cell Ranger genes are not in Velocyto's features, e.g. "
                         f"{counts.var_names[genes < 0][0]}")
    if (cells < 0).any():
        raise SystemExit(f"{int((cells < 0).sum())} Cell Ranger cells are not in Velocyto's barcodes, e.g. "
                         f"{counts.obs_names[cells < 0][0]}")

    layers = {}
    for name in ("spliced", "unspliced", "ambiguous"):
        matrix = scipy.io.mmread(velocyto / f"{name}.mtx.gz")  # features x barcodes
        matrix = sp.csr_matrix(matrix.T)[cells][:, genes]
        layers[name] = sp.csr_matrix(matrix, dtype=np.int32)
    counts.X = sp.csr_matrix(counts.X, dtype=np.int32)
    counts.layers.update(layers)
    counts.write_h5ad(out, compression="gzip")

    total = {k: float(v.sum()) for k, v in layers.items()}
    layer_sum = sum(np.asarray(v.sum(axis=1)).ravel() for v in layers.values())
    x_sum = np.asarray(counts.X.sum(axis=1)).ravel()
    summary = {
        "n_obs": int(counts.n_obs),
        "n_vars": int(counts.n_vars),
        "x_total": float(x_sum.sum()),
        "layers_total": total,
        "share": {k: round(v / sum(total.values()), 4) for k, v in total.items()},
        "layers_over_x": round(float(layer_sum.sum() / x_sum.sum()), 4),
        "log_r_per_cell": round(float(np.corrcoef(np.log1p(x_sum), np.log1p(layer_sum))[0, 1]), 4),
        "cells_without_layer_counts": int((layer_sum == 0).sum()),
    }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main(*sys.argv[1:4])
