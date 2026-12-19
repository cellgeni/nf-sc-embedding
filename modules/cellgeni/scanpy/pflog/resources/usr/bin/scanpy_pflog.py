#!/usr/bin/env python3
"""PFlog, the shifted centred log-ratio of the counts (scanpy >= 1.13's pp.normalize_shifted_clr).

Writes <prefix>.pflog.h5ad: X = log1p(4 alpha x) minus the cell's mean of log1p(4 alpha x) over every gene, as dense
float32, the cell names and the genes (with the mask's selection statistics when --selected is given), and no counts.
Also <prefix>.pflog.json, a summary. CPU only.

alpha is the dataset's negative binomial overdispersion: --alpha, or else estimated as scanpy does, by least squares
of var_g = mu_g + alpha mu_g^2 over the genes (population variances), alpha = sum_g (var_g - mu_g) mu_g^2 / sum_g mu_g^4,
which must be positive. The estimate and the centring are always over every gene. With --selected (a feature mask:
var['selected'], matched to the input by name), only the selected genes are written, with the values the whole matrix
would give them. A cell without counts gets zeros. Counts are read from --counts-key (X, layers/<name> or raw/X) and
must be whole numbers.

log1p(4 alpha x) keeps the counts' zeros, so the script works on the sparse counts and stores only the written genes
densely: the output takes cells x genes x 4 bytes.
"""

import argparse
import importlib.metadata
import json
import logging
import os
import platform
import sys
import time

CHUNK = 4096  # cells per block while writing the dense values
log = logging.getLogger("pflog")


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
    """Refuse non-integer values: log-normalised data passed as counts would be transformed twice."""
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


def overdispersion(counts):
    """scanpy's estimate of alpha from the counts (CSR), in float64."""
    import numpy as np

    n = counts.shape[0]
    mu = np.asarray(counts.sum(axis=0), dtype=np.float64).ravel() / n
    squares = counts.copy()
    squares.data = squares.data.astype(np.float64) ** 2
    var = np.asarray(squares.sum(axis=0)).ravel() / n - mu**2
    mu2 = mu**2
    denominator = np.sum(mu2 * mu2)
    if denominator == 0:
        raise SystemExit("cannot estimate alpha: every gene has zero mean")
    return float(np.sum((var - mu) * mu2) / denominator)


def pflog(counts, columns, alpha):
    """The PFlog values of `columns` (indices into counts' genes), dense float32, centred by each cell's mean over
    every gene."""
    import numpy as np

    logs = counts.copy()
    logs.data = np.log1p(logs.data.astype(np.float64) * (4.0 * alpha))
    centre = np.asarray(logs.sum(axis=1)).ravel() / logs.shape[1]
    picked = logs[:, columns].tocsr()
    del logs
    out = np.empty((counts.shape[0], len(columns)), dtype=np.float32)
    for start in range(0, counts.shape[0], CHUNK):
        rows = slice(start, start + CHUNK)
        out[rows] = picked[rows].toarray() - centre[rows, None]
    return out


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
    parser.add_argument("--alpha", type=float, help="negative binomial overdispersion (default: estimated)")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    start = time.time()
    if args.alpha is not None and not args.alpha > 0:
        raise SystemExit(f"--alpha must be positive, not {args.alpha}")

    import anndata as ad
    import numpy as np
    import pandas as pd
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

    alpha = args.alpha if args.alpha is not None else overdispersion(counts)
    if not alpha > 0:
        raise SystemExit(f"the estimated overdispersion is not positive (alpha = {alpha:.4g}): the counts look "
                         "underdispersed; give alpha explicitly")
    var = pd.DataFrame(index=var_names)
    columns = np.arange(len(var_names))
    if args.selected:
        mask_var = read_mask(args.selected, var_names)
        mask = mask_var["selected"].to_numpy(dtype=bool)
        if mask.sum() < 2:
            raise SystemExit(f"the feature mask selects {int(mask.sum())} genes")
        columns = np.flatnonzero(mask)
        var = mask_var.loc[mask].drop(columns="selected")
    n_empty = int(np.count_nonzero(np.diff(counts.indptr) == 0))
    log.info("PFlog of %d genes (alpha %.4g%s): %.1f GB dense", len(columns), alpha,
             "" if args.alpha is not None else ", estimated", counts.shape[0] * len(columns) * 4 / 1e9)
    x = pflog(counts, columns, alpha)
    del counts
    adata = ad.AnnData(X=x, obs=pd.DataFrame(index=obs_names), var=var)
    params = {"counts_key": args.counts_key, "alpha": args.alpha, "selected": bool(args.selected)}
    adata.uns["pflog"] = {k: v for k, v in params.items() if v is not None} | {"alpha_used": alpha}
    adata.write_h5ad(f"{args.prefix}.pflog.h5ad")

    summary = {
        "step": "pflog",
        "n_obs": int(adata.n_obs),
        "n_vars_in": int(len(var_names)),
        "n_vars": int(adata.n_vars),
        "params": params,
        "alpha_used": alpha,
        "n_obs_without_counts": n_empty,
        "device": "cpu",
        "versions": versions("anndata", "numpy", "scanpy"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.pflog.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    log.info("wrote %d of %d genes", adata.n_vars, len(var_names))
    return 0


if __name__ == "__main__":
    sys.exit(main())
