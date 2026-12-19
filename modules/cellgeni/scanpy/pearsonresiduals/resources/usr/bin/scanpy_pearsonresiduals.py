#!/usr/bin/env python3
"""Analytic Pearson residuals of the counts (Lause et al. 2021; scanpy's experimental normalize_pearson_residuals).

Writes <prefix>.pearson_residuals.h5ad: X = the residuals as dense float32, the cell names and the genes (with the
mask's selection statistics when --selected is given), and no counts. Also <prefix>.pearson_residuals.json, a summary.
CPU only.

Each count x_cg gets the expected count mu_cg = (cell total)(gene total) / (grand total) of a negative binomial with
overdispersion --theta shared across genes, and the residual (x_cg - mu_cg) / sqrt(mu_cg + mu_cg^2 / theta), clipped to
[-clip, clip] (--clip, default sqrt(number of cells)). A gene or cell without counts gets residuals of 0. The totals
are always over every gene and cell. With --selected (a feature mask: var['selected'], matched to the input by name),
only the selected genes are written, with the values the whole matrix would give them: scanpy's
recipe_pearson_residuals computes them on the selected genes alone, whose cell totals differ. Counts are read from
--counts-key (X, layers/<name> or raw/X) and must be whole numbers.

Every residual is stored: the output takes cells x genes x 4 bytes.
"""

import argparse
import importlib.metadata
import json
import logging
import os
import platform
import sys
import time

CHUNK = 4096  # cells per block while writing the dense residuals
log = logging.getLogger("pearson_residuals")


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
    """Refuse non-integer values: residuals of normalised values would mean nothing."""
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


def residuals(counts, columns, theta, clip):
    """The clipped residuals of `columns` (indices into counts' genes), dense float32, with mu from every gene's and
    every cell's totals (float64), and how many residuals were clipped."""
    import numpy as np

    cell_sums = np.asarray(counts.sum(axis=1), dtype=np.float64).ravel()
    gene_sums = np.asarray(counts.sum(axis=0), dtype=np.float64).ravel()[columns]
    total = cell_sums.sum()
    picked = counts[:, columns].tocsr()
    out = np.empty((counts.shape[0], len(columns)), dtype=np.float32)
    clipped = 0
    for start in range(0, counts.shape[0], CHUNK):
        rows = slice(start, start + CHUNK)
        mu = np.outer(cell_sums[rows], gene_sums) / (total if total != 0 else 1)
        diff = picked[rows].toarray().astype(np.float64) - mu
        block = np.divide(diff, np.sqrt(mu + mu**2 / theta), out=np.zeros_like(diff), where=mu != 0)
        clipped += int(np.count_nonzero(np.abs(block) > clip))
        out[rows] = np.clip(block, -clip, clip)
    return out, clipped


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
    parser.add_argument("--theta", type=float, default=100.0, help="negative binomial overdispersion (default 100)")
    parser.add_argument("--clip", type=float, help="clip residuals to [-clip, clip] (default sqrt(number of cells))")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    start = time.time()
    if not args.theta > 0:
        raise SystemExit(f"--theta must be positive, not {args.theta}")
    if args.clip is not None and args.clip < 0:
        raise SystemExit(f"--clip must be 0 or more, not {args.clip}")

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

    var = pd.DataFrame(index=var_names)
    columns = np.arange(len(var_names))
    if args.selected:
        mask_var = read_mask(args.selected, var_names)
        mask = mask_var["selected"].to_numpy(dtype=bool)
        if mask.sum() < 2:
            raise SystemExit(f"the feature mask selects {int(mask.sum())} genes")
        columns = np.flatnonzero(mask)
        var = mask_var.loc[mask].drop(columns="selected")
    clip = args.clip if args.clip is not None else float(np.sqrt(counts.shape[0]))
    log.info("residuals of %d genes (theta %g, clip %g): %.1f GB dense", len(columns), args.theta, clip,
             counts.shape[0] * len(columns) * 4 / 1e9)
    x, clipped = residuals(counts, columns, args.theta, clip)
    del counts
    adata = ad.AnnData(X=x, obs=pd.DataFrame(index=obs_names), var=var)
    params = {"counts_key": args.counts_key, "theta": args.theta, "clip": args.clip, "selected": bool(args.selected)}
    adata.uns["pearson_residuals"] = {k: v for k, v in params.items() if v is not None} | {"clip_used": clip}
    adata.write_h5ad(f"{args.prefix}.pearson_residuals.h5ad")

    summary = {
        "step": "pearson_residuals",
        "n_obs": int(adata.n_obs),
        "n_vars_in": int(len(var_names)),
        "n_vars": int(adata.n_vars),
        "params": params,
        "clip_used": clip,
        "clipped_fraction": round(clipped / max(x.size, 1), 6),
        "device": "cpu",
        "versions": versions("anndata", "numpy", "scanpy"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.pearson_residuals.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    log.info("wrote %d of %d genes", adata.n_vars, len(var_names))
    return 0


if __name__ == "__main__":
    sys.exit(main())
