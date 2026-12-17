#!/usr/bin/env python3
"""TF-IDF of ATAC counts, with muon's formula.

Writes <prefix>.tfidf.h5ad: X = TF-IDF as float32 CSR, the cell names and the features (with the mask's selection
statistics when --selected is given), and no counts. Also <prefix>.tfidf.json, a summary. CPU only.

TF = counts / total counts of the cell x --scale-factor, then log1p; IDF = number of cells / total counts of the
peak, then log1p; TF-IDF = TF x IDF. Cell totals are always over every feature; with --selected (a feature mask:
var['selected'], matched to the input by name) only the selected features are written, as in Signac (RunTFIDF on every
peak, then the top ones). Empty cells and peaks stay zero. Counts come from --counts-key (X, layers/<name> or raw/X).

The stored values are scaled where they are: muon multiplies by diagonal matrices instead, which copies the matrix
twice (on the GPU that was a cuSPARSE SpGEMM, which failed with CUSPARSE_STATUS_INSUFFICIENT_RESOURCES at 1.35e9
non-zeros).
"""

import argparse
import importlib.metadata
import json
import logging
import os
import platform
import sys
import time

log = logging.getLogger("tfidf")


def open_store(path):
    if str(path).rstrip("/").endswith(".zarr") or os.path.isdir(path):
        import zarr

        return zarr.open(str(path), mode="r")
    import h5py

    return h5py.File(path, "r")


def axis_names(store, axis):
    from anndata.io import read_elem

    group = store[axis]
    return read_elem(group[group.attrs["_index"]])


def read_mask(path, var_names):
    """The mask's var (var['selected'] and the selection statistics), in the order of var_names."""
    import anndata as ad

    var = ad.read_h5ad(path).var
    if "selected" not in var:
        raise SystemExit(f"{path} has no var['selected']: give a feature mask")
    if not var.index.equals(var_names):
        if set(var.index) != set(var_names):
            raise SystemExit("the feature mask was made for other features than this object's")
        var = var.reindex(var_names)
    return var


def tfidf(counts, scale_factor, cell_totals=None):
    """muon's TF-IDF of a CSR float32 count matrix whose entries are each stored once, computed in place.

    cell_totals, each cell's total counts, default to the matrix's own row sums; main passes the totals over every
    feature when the matrix holds the selected ones.
    """
    import numpy as np

    n_cells = counts.shape[0]
    if cell_totals is None:
        cell_totals = counts.sum(axis=1)
    cell_totals = np.asarray(cell_totals, dtype=np.float32).ravel()
    peak_totals = np.asarray(counts.sum(axis=0)).ravel()
    inv_cell = np.where(cell_totals > 0, 1.0 / np.maximum(cell_totals, 1), 0).astype(np.float32)
    idf = np.log1p(np.where(peak_totals > 0, n_cells / np.maximum(peak_totals, 1), 0)).astype(np.float32)
    scale = np.float32(scale_factor if scale_factor not in (None, 0) else 1)
    data = counts.data
    data *= np.repeat(inv_cell, np.diff(counts.indptr))
    if scale != 1:
        data *= scale
    np.log1p(data, out=data)
    data *= idf[counts.indices]
    if not np.all(data):
        counts.eliminate_zeros()
    return counts


def versions(*packages):
    found = {"python": platform.python_version()}
    for package in packages:
        try:
            found[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            pass
    return found


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--adata", required=True, help="dataset object (.h5ad or .zarr)")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--counts-key", default="X", help="element with the peak counts: X, layers/<name> or raw/X")
    parser.add_argument("--selected", help="feature mask (var['selected']): write these features only")
    parser.add_argument("--scale-factor", type=float, default=1e4, help="multiplies TF before the log")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    start = time.time()

    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp
    from anndata.io import read_elem

    store = open_store(args.adata)
    try:
        if args.counts_key not in store:
            raise SystemExit(f"no element {args.counts_key} in the input")
        obs_names = pd.Index(axis_names(store, "obs"))
        var_names = pd.Index(axis_names(store, "var"))
        counts = read_elem(store[args.counts_key])
    finally:
        if hasattr(store, "close"):
            store.close()
    counts = sp.csr_matrix(counts) if not sp.issparse(counts) or counts.format != "csr" else counts
    counts.sum_duplicates()  # tfidf scales stored values, so each entry must be stored once
    if counts.dtype != np.float32:
        counts = counts.astype(np.float32)
    if counts.nnz and counts.data.min() < 0:
        raise SystemExit("the counts hold negative values: point --counts-key at raw counts")
    cell_totals = np.asarray(counts.sum(axis=1)).ravel()  # over every feature, before the selection
    var = pd.DataFrame(index=var_names)
    if args.selected:
        mask_var = read_mask(args.selected, var_names)
        mask = mask_var["selected"].to_numpy(dtype=bool)
        if mask.sum() < 2:
            raise SystemExit(f"the feature mask selects {int(mask.sum())} features")
        counts = counts[:, np.flatnonzero(mask)]
        var = mask_var.loc[mask].drop(columns="selected")
    log.info("%d cells x %d of %d peaks, %d non-zeros", counts.shape[0], counts.shape[1], len(var_names), counts.nnz)
    matrix = tfidf(counts, args.scale_factor, cell_totals)

    params = {"counts_key": args.counts_key, "scale_factor": args.scale_factor, "selected": bool(args.selected)}
    out = ad.AnnData(X=matrix, obs=pd.DataFrame(index=obs_names), var=var,
                     uns={"tfidf": {k: v for k, v in params.items() if v is not None}})
    out.write_h5ad(f"{args.prefix}.tfidf.h5ad")
    summary = {
        "step": "tfidf",
        "n_obs": int(out.n_obs),
        "n_vars_in": int(len(var_names)),
        "n_vars": int(out.n_vars),
        "params": params,
        "device": "cpu",
        "versions": versions("anndata", "numpy", "scipy"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.tfidf.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
