#!/usr/bin/env python3
"""Residual regression on the GPU: regresses obs covariates out of each gene of an RNA matrix (rapids-singlecell's
pp.regress_out).

The matrix is --matrix-key of --matrix (normally scanpy/hvg's or scanpy/log1pnorm's output), or of --adata when
--matrix is not given, limited to var['selected'] of --selected (a feature mask, matched by name) when given. The
covariates (--keys, obs columns joined by commas) come from --adata's obs, matched by cell name. total_counts and
n_genes_by_counts, when --adata has no such column, are computed from its counts (--counts-key), as scanpy's
calculate_qc_metrics names them. Several covariates must all be numeric; one categorical covariate alone regresses
out its categories' means.

Writes <prefix>.regress.h5ad: the residuals as a dense float32 X, with the cell and gene names (no obs columns), and
<prefix>.regress.json, a summary. cellgeni/scanpy/regressout is the CPU counterpart, with the same options and
outputs.
"""

import argparse
import importlib.metadata
import json
import logging
import os
import platform
import sys
import time

log = logging.getLogger("regress")
COMPUTED = ("total_counts", "n_genes_by_counts")


def gpu_init():
    import cupy
    import rmm
    from rmm.allocators.cupy import rmm_cupy_allocator

    if cupy.cuda.runtime.getDeviceCount() < 1:
        raise SystemExit("no GPU is visible: this module runs on a GPU only (cellgeni/scanpy/regressout runs on CPU)")
    rmm.reinitialize(managed_memory=True, pool_allocator=False)
    cupy.cuda.set_allocator(rmm_cupy_allocator)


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
    """Cell names, gene names and the matrix at key (float32, CSR if sparse), limited to the mask's genes."""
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
    matrix = sp.csr_matrix(matrix, dtype=np.float32) if sp.issparse(matrix) else np.asarray(matrix, np.float32)
    if selected:
        selection = ad.read_h5ad(selected).var["selected"]
        if not selection.index.equals(var_names):
            if set(selection.index) != set(var_names):
                raise SystemExit("the feature mask was made for other genes than this object's")
            selection = selection.reindex(var_names)
        mask = selection.to_numpy(dtype=bool)
        matrix, var_names = matrix[:, np.flatnonzero(mask)], var_names[mask]
    return obs_names, var_names, matrix


def covariates(path, keys, counts_key, obs_names):
    """The covariate columns of the object's obs, in obs_names' order; total_counts and n_genes_by_counts computed
    from the counts when the object has no such column."""
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp
    from anndata.io import read_elem

    store = open_store(path)
    try:
        obs = read_elem(store["obs"])
        missing = [k for k in keys if k not in obs and k not in COMPUTED]
        if missing:
            raise SystemExit(f"no obs column {', '.join(missing)} in the dataset (regress names obs columns; "
                             f"{' and '.join(COMPUTED)} are computed from the counts when missing)")
        computed = [k for k in keys if k not in obs]
        if computed:
            if counts_key not in store:
                raise SystemExit(f"no element {counts_key} in the dataset, to compute {', '.join(computed)}")
            counts = read_elem(store[counts_key])
            counts = sp.csr_matrix(counts) if sp.issparse(counts) else np.asarray(counts)
            if "total_counts" in computed:
                obs["total_counts"] = np.asarray(counts.sum(axis=1)).ravel().astype(np.float64)
            if "n_genes_by_counts" in computed:
                nonzero = counts.getnnz(axis=1) if sp.issparse(counts) else (counts != 0).sum(axis=1)
                obs["n_genes_by_counts"] = np.asarray(nonzero).ravel().astype(np.float64)
            log.info("computed %s from %s", ", ".join(computed), counts_key)
    finally:
        if hasattr(store, "close"):
            store.close()
    if not obs_names.isin(obs.index).all():
        raise SystemExit("the matrix holds cells the dataset does not")
    table = obs.loc[obs_names, keys]
    categorical = [k for k in keys if not pd.api.types.is_numeric_dtype(table[k])]
    if categorical and len(keys) > 1:
        raise SystemExit(f"{', '.join(categorical)} is not numeric: several covariates must all be numeric (one "
                         "categorical covariate alone regresses out its categories' means)")
    if table.isna().any().any():
        raise SystemExit(f"missing values in {', '.join(k for k in keys if table[k].isna().any())}")
    if categorical:
        table[keys[0]] = table[keys[0]].astype("category")
    return table, computed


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
    parser.add_argument("--adata", required=True, help="the dataset (.h5ad or .zarr): obs, and the counts")
    parser.add_argument("--matrix", help="object with the matrix to correct (default: --adata)")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--matrix-key", default="X", help="element with the matrix: X, layers/<name> or raw/X")
    parser.add_argument("--counts-key", default="X", help="--adata's counts, for total_counts and n_genes_by_counts")
    parser.add_argument("--selected", help="feature mask, var['selected'] (default: every gene)")
    parser.add_argument("--keys", required=True, help="obs columns to regress out, joined by commas")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    start = time.time()

    import anndata as ad
    import numpy as np
    import pandas as pd

    keys = [k.strip() for k in args.keys.split(",") if k.strip()]
    if not keys:
        raise SystemExit("--keys names no obs column")
    obs_names, var_names, matrix = read_matrix(args.matrix or args.adata, args.matrix_key, args.selected)
    table, computed = covariates(args.adata, keys, args.counts_key, obs_names)
    log.info("regressing %s out of %d cells x %d genes", ", ".join(keys), len(obs_names), len(var_names))

    gpu_init()
    import rapids_singlecell as rsc

    # dense on the GPU: regress_out writes dense residuals either way
    dense = matrix.toarray() if hasattr(matrix, "toarray") else matrix
    adata = ad.AnnData(X=dense, obs=table, var=pd.DataFrame(index=var_names))
    del matrix, dense
    rsc.get.anndata_to_GPU(adata)
    rsc.pp.regress_out(adata, keys)
    rsc.get.anndata_to_CPU(adata)
    residuals = np.asarray(adata.X, dtype=np.float32)
    out = ad.AnnData(X=residuals, obs=pd.DataFrame(index=obs_names), var=pd.DataFrame(index=var_names))
    out.write_h5ad(f"{args.prefix}.regress.h5ad")

    summary = {
        "step": "regress",
        "n_obs": int(out.n_obs),
        "n_vars": int(out.n_vars),
        "keys": keys,
        "computed": computed,
        "finite": bool(np.isfinite(residuals).all()),
        "params": {"matrix_key": args.matrix_key, "counts_key": args.counts_key, "keys": keys},
        "device": "gpu",
        "versions": versions("anndata", "rapids-singlecell-cu12", "cupy-cuda12x"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.regress.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
