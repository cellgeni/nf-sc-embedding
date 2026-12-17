#!/usr/bin/env python3
"""Normalise each cell's total counts, then log1p (scanpy's normalize_total and log1p).

Writes <prefix>.log1pnorm.h5ad: X = log1p(counts / cell total x --target-sum) as float32 CSR, the cell names and the
genes (with the mask's selection statistics when --selected is given), and no counts. Also <prefix>.log1pnorm.json,
a summary. CPU only.

Cell totals are always over every gene. With --selected (a feature mask: var['selected'], matched to the input by
name), only the selected genes are written, with the values the whole matrix would give them. Counts are read from
--counts-key (X, layers/<name> or raw/X) and must be whole numbers: X is never assumed to hold counts.
"""

import argparse
import importlib.metadata
import json
import logging
import os
import platform
import sys
import time

log = logging.getLogger("log1pnorm")


def open_store(path):
    """Root group of an .h5ad (h5py) or .zarr (zarr) store."""
    if str(path).rstrip("/").endswith(".zarr") or os.path.isdir(path):
        import zarr

        return zarr.open(str(path), mode="r")
    import h5py

    return h5py.File(path, "r")


def axis_names(store, axis):
    from anndata.io import read_elem

    group = store[axis]
    return read_elem(group[group.attrs["_index"]])


def check_counts(matrix, n=1_000_000):
    """Refuse non-integer values: log-normalised data passed as counts would be normalised twice."""
    import numpy as np

    data = matrix.data[:n]
    if data.size and (np.any(data < 0) or not np.all(np.equal(np.mod(data, 1), 0))):
        raise SystemExit("the counts are not whole numbers: point --counts-key at raw counts")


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
    parser.add_argument("--counts-key", default="X", help="element with the counts: X, layers/<name> or raw/X")
    parser.add_argument("--selected", help="feature mask (var['selected']): write these genes only")
    parser.add_argument("--target-sum", type=float, help="total per cell after normalisation (default: median)")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    start = time.time()

    import anndata as ad
    import numpy as np
    import pandas as pd
    import scanpy as sc
    import scipy.sparse as sp
    from anndata.io import read_elem

    store = open_store(args.adata)
    try:
        if args.counts_key not in store:
            raise SystemExit(f"no element {args.counts_key} in the input: set the counts key to X, layers/<name> or "
                             "raw/X")
        obs_names = pd.Index(axis_names(store, "obs"))
        var_names = pd.Index(axis_names(store, "var"))
        counts = read_elem(store[args.counts_key])
    finally:
        if hasattr(store, "close"):
            store.close()
    counts = sp.csr_matrix(counts, dtype=np.float32) if sp.issparse(counts) else sp.csr_matrix(
        np.asarray(counts, dtype=np.float32))
    check_counts(counts)
    log.info("%d cells x %d genes, %d non-zeros", counts.shape[0], counts.shape[1], counts.nnz)

    adata = ad.AnnData(X=counts, obs=pd.DataFrame(index=obs_names), var=pd.DataFrame(index=var_names))
    del counts
    sc.pp.normalize_total(adata, target_sum=args.target_sum)  # totals over every gene
    if args.selected:
        mask_var = read_mask(args.selected, var_names)
        mask = mask_var["selected"].to_numpy(dtype=bool)
        if mask.sum() < 2:
            raise SystemExit(f"the feature mask selects {int(mask.sum())} genes")
        adata = adata[:, mask].copy()
        adata.var = mask_var.loc[mask].drop(columns="selected")
    sc.pp.log1p(adata)
    adata.X = sp.csr_matrix(adata.X, dtype=np.float32)
    params = {"counts_key": args.counts_key, "target_sum": args.target_sum, "selected": bool(args.selected)}
    adata.uns["log1pnorm"] = {k: v for k, v in params.items() if v is not None}
    adata.write_h5ad(f"{args.prefix}.log1pnorm.h5ad")

    summary = {
        "step": "log1pnorm",
        "n_obs": int(adata.n_obs),
        "n_vars_in": int(len(var_names)),
        "n_vars": int(adata.n_vars),
        "params": params,
        "device": "cpu",
        "versions": versions("anndata", "scanpy"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.log1pnorm.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    log.info("wrote %d of %d genes", adata.n_vars, len(var_names))
    return 0


if __name__ == "__main__":
    sys.exit(main())
