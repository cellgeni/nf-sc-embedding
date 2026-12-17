#!/usr/bin/env python3
"""Prepare an RNA dataset for its embeddings: normalise total counts per cell, log1p, select highly variable genes.

Writes <prefix>.preprocess.h5ad with the highly variable genes only: X log-normalised (float32 CSR), layers['counts']
their raw counts, var the selection statistics, obs the cell names (and the batch column with --batch-key). Also
<prefix>.preprocess.json, a summary. scanpy on CPU, rapids-singlecell with --gpu.

Counts are read from --counts-key (X, layers/<name> or raw/X) and must be whole numbers: X is never assumed to hold
counts. Flavours seurat and cell_ranger select on the log-normalised values, seurat_v3 and seurat_v3_paper on the
counts; --batch-key selects within each batch and merges. Genes without counts are left out before the selection,
as scanpy's recipe_zheng17 does.
"""

import argparse
import importlib.metadata
import json
import logging
import os
import platform
import sys
import time

COUNT_FLAVORS = ("seurat_v3", "seurat_v3_paper")
NNZ_LIMIT = 2**31 - 1
log = logging.getLogger("preprocess")


def open_store(path):
    """Root group of an .h5ad (h5py) or .zarr (zarr) store."""
    if str(path).rstrip("/").endswith(".zarr") or os.path.isdir(path):
        import zarr

        return zarr.open(str(path), mode="r")
    import h5py

    return h5py.File(path, "r")


def read_counts(store, key):
    from anndata.io import read_elem

    if key not in store:
        raise SystemExit(f"no element {key} in the input: set the counts key to X, layers/<name> or raw/X")
    return read_elem(store[key])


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


def gpu_init():
    import cupy
    import rmm
    from rmm.allocators.cupy import rmm_cupy_allocator

    if cupy.cuda.runtime.getDeviceCount() < 1:
        raise SystemExit("--gpu was given but no GPU is visible")
    rmm.reinitialize(managed_memory=True, pool_allocator=False)
    cupy.cuda.set_allocator(rmm_cupy_allocator)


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
    parser.add_argument("--target-sum", type=float, help="total per cell after normalisation (default: median)")
    parser.add_argument("--flavor", default="seurat", choices=["seurat", "cell_ranger", *COUNT_FLAVORS])
    parser.add_argument("--n-top-genes", type=int, default=5000)
    parser.add_argument("--batch-key", help="obs column: select genes within each batch, then merge")
    parser.add_argument("--gpu", action="store_true", help="compute on the GPU")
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
        obs = read_elem(store["obs"])
        var_names = axis_names(store, "var")
        counts = read_counts(store, args.counts_key)
    finally:
        if hasattr(store, "close"):
            store.close()
    counts = sp.csr_matrix(counts, dtype=np.float32) if sp.issparse(counts) else sp.csr_matrix(
        np.asarray(counts, dtype=np.float32))
    check_counts(counts)
    log.info("%d cells x %d genes, %d non-zeros", counts.shape[0], counts.shape[1], counts.nnz)

    adata = ad.AnnData(X=counts, obs=pd.DataFrame(index=obs.index), var=pd.DataFrame(index=var_names))
    if args.batch_key:
        if args.batch_key not in obs:
            raise SystemExit(f"--batch-key {args.batch_key} is not an obs column")
        adata.obs[args.batch_key] = pd.Categorical(obs[args.batch_key].astype(str).to_numpy())
    # Genes without counts are left out before the selection, as scanpy's recipe_zheng17 does: cell_ranger bins genes by
    # percentiles of their mean, which fails when more than 10% of them have no counts (pandas: "Bin edges must be
    # unique") and otherwise skews the lowest bin. rapids-singlecell 0.18 also let them through its cut-off (their
    # normalised dispersion is NaN, which it maps to 0).
    n_genes = adata.n_vars
    expressed = np.bincount(counts.indices[counts.data != 0], minlength=n_genes) > 0
    if not expressed.all():
        log.info("%d genes without counts left out before the selection", int((~expressed).sum()))
        adata = adata[:, expressed].copy()
    adata.layers["counts"] = adata.X.copy()
    hvg_options = {
        "flavor": args.flavor,
        "n_top_genes": args.n_top_genes,
        "batch_key": args.batch_key,
        "layer": "counts" if args.flavor in COUNT_FLAVORS else None,
    }

    if args.gpu:
        if counts.nnz > NNZ_LIMIT:
            raise SystemExit(f"{counts.nnz} non-zeros overflow cuSPARSE's int32 indices: run preprocess on CPU")
        gpu_init()
        import rapids_singlecell as rsc

        rsc.get.anndata_to_GPU(adata, convert_all=True)
        rsc.pp.normalize_total(adata, target_sum=args.target_sum)
        rsc.pp.log1p(adata)
        rsc.pp.highly_variable_genes(adata, **hvg_options)
        rsc.get.anndata_to_CPU(adata, convert_all=True)
    else:
        import scanpy as sc

        sc.pp.normalize_total(adata, target_sum=args.target_sum)
        sc.pp.log1p(adata)
        sc.pp.highly_variable_genes(adata, **hvg_options)

    selected = adata.var["highly_variable"].to_numpy(dtype=bool)
    if selected.sum() < 2:
        raise SystemExit(f"only {int(selected.sum())} highly variable genes: raise --n-top-genes")
    prepared = adata[:, selected].copy()
    prepared.X = sp.csr_matrix(prepared.X, dtype=np.float32)
    prepared.layers["counts"] = sp.csr_matrix(prepared.layers["counts"], dtype=np.float32)
    params = {
        "counts_key": args.counts_key, "target_sum": args.target_sum, "flavor": args.flavor,
        "n_top_genes": args.n_top_genes, "batch_key": args.batch_key, "gpu": args.gpu,
    }
    prepared.uns["preprocess"] = {k: v for k, v in params.items() if v is not None}
    prepared.write_h5ad(f"{args.prefix}.preprocess.h5ad")

    summary = {
        "step": "preprocess",
        "n_obs": int(prepared.n_obs),
        "n_vars_in": int(n_genes),
        "n_vars": int(prepared.n_vars),
        "params": params,
        "device": "gpu" if args.gpu else "cpu",
        "versions": versions("anndata", "scanpy", "rapids-singlecell-cu12"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.preprocess.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    log.info("kept %d of %d genes", prepared.n_vars, adata.n_vars)
    return 0


if __name__ == "__main__":
    sys.exit(main())
