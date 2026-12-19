#!/usr/bin/env python3
"""Scaling: puts each gene of an RNA matrix on a common scale, across all cells or within each group of cells.

The matrix is --matrix-key of --matrix (normally scanpy/hvg's, scanpy/log1pnorm's or scanpy/regressout's output), or
of --adata when --matrix is not given, limited to var['selected'] of --selected (a feature mask, matched by name) when
given. --by names an obs column of --adata, matched by cell name: each of its groups is scaled on its own, so a gene's
mean (or median) and spread become the same in every group. Without --by, all cells form one group.

  zscore  (x - mean) / sd, with the sample standard deviation (scanpy's pp.scale, once per group with mask_obs)
  robust  (x - median) / (1.4826 MAD), the median absolute deviation scaled to equal the standard deviation of normal
          data. A gene whose MAD is 0 in a group (half its values or more are one value, as zeros are in most genes of
          a sparse matrix) is divided by its standard deviation there instead; the summary counts them (sd_fallback).

A gene that is constant in a group becomes 0 there. Both clip the scaled values to [-max_value, max_value] when
--max-value is given.

Writes <prefix>.scale.h5ad: the scaled values as a dense float32 X, with the cell and gene names (no obs columns), and
<prefix>.scale.json, a summary.
"""

import argparse
import importlib.metadata
import json
import logging
import os
import platform
import sys
import time

log = logging.getLogger("scale")
MAD_TO_SD = 1.4826


def open_store(path):
    if str(path).rstrip("/").endswith(".zarr") or os.path.isdir(path):
        import zarr

        return zarr.open(str(path), mode="r")
    import h5py

    return h5py.File(path, "r")


def read_index(store, group):
    import pandas as pd
    from anndata.io import read_elem

    return pd.Index(read_elem(store[group][store[group].attrs["_index"]]))


def read_matrix(path, key, selected=None):
    """Cell names, gene names and the matrix at key as a dense float32 array, limited to the mask's genes."""
    import anndata as ad
    import numpy as np
    import scipy.sparse as sp
    from anndata.io import read_elem

    store = open_store(path)
    try:
        if key not in store:
            raise SystemExit(f"no element {key} in {path}")
        obs_names, var_names = read_index(store, "obs"), read_index(store, "var")
        matrix = read_elem(store[key])
    finally:
        if hasattr(store, "close"):
            store.close()
    if selected:
        selection = ad.read_h5ad(selected).var["selected"]
        if not selection.index.equals(var_names):
            if set(selection.index) != set(var_names):
                raise SystemExit("the feature mask was made for other genes than this object's")
            selection = selection.reindex(var_names)
        mask = selection.to_numpy(dtype=bool)
        matrix, var_names = matrix[:, np.flatnonzero(mask)], var_names[mask]
    matrix = matrix.toarray() if sp.issparse(matrix) else matrix
    return obs_names, var_names, np.asarray(matrix, dtype=np.float32)


def groups_of(path, key, obs_names):
    """The groups of obs column key, in obs_names' order, as strings."""
    from anndata.io import read_elem

    store = open_store(path)
    try:
        obs = read_elem(store["obs"])
    finally:
        if hasattr(store, "close"):
            store.close()
    if key not in obs:
        raise SystemExit(f"no obs column {key} in the dataset (scale_by names an obs column)")
    if not obs_names.isin(obs.index).all():
        raise SystemExit("the matrix holds cells the dataset does not")
    column = obs.loc[obs_names, key]
    if column.isna().any():
        raise SystemExit(f"{int(column.isna().sum())} cells have no {key}: every cell needs a group to be scaled in")
    return column.astype(str).to_numpy()


def robust(block, max_value):
    """(x - median) / (1.4826 MAD) of each column, the standard deviation where the MAD is 0, 1 where that is 0 too.
    Returns the scaled block and the number of columns that fell back to the standard deviation."""
    import numpy as np

    centre = np.median(block, axis=0)
    centred = block - centre
    spread = MAD_TO_SD * np.median(np.abs(centred), axis=0)
    flat = spread == 0
    if flat.any():
        sd = block[:, flat].std(axis=0, ddof=1) if block.shape[0] > 1 else np.zeros(int(flat.sum()))
        spread[flat] = np.where(sd > 0, sd, 1.0)
    scaled = centred / spread
    if max_value is not None:
        np.clip(scaled, -max_value, max_value, out=scaled)
    return scaled.astype(np.float32), int(flat.sum())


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
    parser.add_argument("--adata", required=True, help="the dataset (.h5ad or .zarr): obs, and the matrix by default")
    parser.add_argument("--matrix", help="object with the matrix to scale (default: --adata)")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--matrix-key", default="X", help="element with the matrix: X, layers/<name> or raw/X")
    parser.add_argument("--selected", help="feature mask, var['selected'] (default: every gene)")
    parser.add_argument("--method", required=True, choices=["zscore", "robust"])
    parser.add_argument("--by", help="obs column whose groups are scaled separately (default: all cells together)")
    parser.add_argument("--max-value", type=float, help="clip the scaled values to [-max, max] (default: no clipping)")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    start = time.time()
    if args.max_value is not None and args.max_value <= 0:
        raise SystemExit("--max-value must be positive")

    import anndata as ad
    import numpy as np
    import pandas as pd

    obs_names, var_names, matrix = read_matrix(args.matrix or args.adata, args.matrix_key, args.selected)
    groups = groups_of(args.adata, args.by, obs_names) if args.by else np.full(len(obs_names), "all")
    names, sizes = np.unique(groups, return_counts=True)
    small = [f"{n} ({s})" for n, s in zip(names, sizes) if s < 2]
    if small:
        raise SystemExit(f"groups of {args.by} with fewer than 2 cells cannot be scaled: {', '.join(small)}")
    log.info("%s-scaling %d cells x %d genes in %d group(s)%s", args.method, len(obs_names), len(var_names),
             len(names), f" of {args.by}" if args.by else "")

    per_group = {}
    if args.method == "zscore":
        import scanpy as sc

        adata = ad.AnnData(X=matrix, obs=pd.DataFrame(index=obs_names), var=pd.DataFrame(index=var_names))
        del matrix
        for name in names:
            mask = groups == name
            constant = int((adata.X[mask].std(axis=0, ddof=1) == 0).sum())
            sc.pp.scale(adata, max_value=args.max_value, mask_obs=mask if args.by else None)
            per_group[str(name)] = {"n_obs": int(mask.sum()), "constant": constant}
        scaled = np.asarray(adata.X, dtype=np.float32)
    else:
        scaled = np.empty_like(matrix)
        for name in names:
            mask = groups == name
            block = matrix[mask]
            constant = int((block.std(axis=0, ddof=1) == 0).sum())
            scaled[mask], fallback = robust(block, args.max_value)
            per_group[str(name)] = {"n_obs": int(mask.sum()), "constant": constant, "sd_fallback": fallback}
        del matrix
    out = ad.AnnData(X=scaled, obs=pd.DataFrame(index=obs_names), var=pd.DataFrame(index=var_names))
    out.write_h5ad(f"{args.prefix}.scale.h5ad")

    summary = {
        "step": "scale",
        "n_obs": int(out.n_obs),
        "n_vars": int(out.n_vars),
        "method": args.method,
        "by": args.by,
        "n_groups": len(names),
        "groups": per_group,
        "finite": bool(np.isfinite(scaled).all()),
        "params": {"matrix_key": args.matrix_key, "method": args.method, "by": args.by, "max_value": args.max_value},
        "device": "cpu",
        "versions": versions("anndata", "scanpy"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.scale.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
