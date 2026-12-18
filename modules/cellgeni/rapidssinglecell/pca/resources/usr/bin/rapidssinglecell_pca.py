#!/usr/bin/env python3
"""Principal components of an RNA matrix on the GPU (rapids-singlecell): normally the log-normalised highly variable
genes (scanpy/hvg's output).

Writes <prefix>.pca.h5ad, a slim embedding: the cell names, obsm['X_pca'], the genes with varm['PCs'] and
uns['pca'] (variance, variance ratio). Also <prefix>.pca.json, a summary. The matrix is --matrix-key of --adata (X,
layers/<name> or raw/X), limited to var['selected'] of --selected (a feature mask, matched by name) when given.
--scale scales each gene to unit variance in memory first (as sc.pp.scale, clipped at --scale-max-value). Genes with
no stored value are left out (rapids-singlecell's sparse PCA refuses them) and get zero loadings. cellgeni/scanpy/pca
is the CPU counterpart, with the same options and outputs.
"""

import argparse
import importlib.metadata
import json
import logging
import os
import platform
import sys
import time

log = logging.getLogger("pca")


def gpu_init():
    import cupy
    import rmm
    from rmm.allocators.cupy import rmm_cupy_allocator

    if cupy.cuda.runtime.getDeviceCount() < 1:
        raise SystemExit("no GPU is visible: this module runs on a GPU only (cellgeni/scanpy/pca runs on CPU)")
    rmm.reinitialize(managed_memory=True, pool_allocator=False)
    cupy.cuda.set_allocator(rmm_cupy_allocator)


def open_store(path):
    if str(path).rstrip("/").endswith(".zarr") or os.path.isdir(path):
        import zarr

        return zarr.open(str(path), mode="r")
    import h5py

    return h5py.File(path, "r")


def read_matrix(path, key, selected=None):
    """Cell names, gene names and the matrix at key (float32, CSR if sparse), limited to the mask's genes."""
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp
    from anndata.io import read_elem

    store = open_store(path)
    try:
        if key not in store:
            raise SystemExit(f"no element {key} in the input")
        obs_group, var_group = store["obs"], store["var"]
        obs_names = pd.Index(read_elem(obs_group[obs_group.attrs["_index"]]))
        var_names = pd.Index(read_elem(var_group[var_group.attrs["_index"]]))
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


def to_cpu(x):
    return x.get() if type(x).__module__.split(".")[0] in ("cupy", "cupyx") else x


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
    parser.add_argument("--adata", required=True, help="RNA object (.h5ad or .zarr), normally scanpy/hvg's output")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--matrix-key", default="X", help="element with the matrix: X, layers/<name> or raw/X")
    parser.add_argument("--selected", help="feature mask, var['selected'] (default: every gene)")
    parser.add_argument("--n-comps", type=int, default=50)
    parser.add_argument("--no-zero-center", action="store_true", help="truncated SVD of the uncentred matrix")
    parser.add_argument("--svd-solver", help="solver name as rapids-singlecell knows it (default: its own)")
    parser.add_argument("--scale", action="store_true", help="scale each gene to unit variance first")
    parser.add_argument("--scale-max-value", type=float, help="clip scaled values (with --scale)")
    parser.add_argument("--seed", type=int, default=4)
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    start = time.time()

    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    obs_names, var_names, matrix = read_matrix(args.adata, args.matrix_key, args.selected)
    n_comps = min(args.n_comps, len(obs_names) - 1, len(var_names) - 1)
    if n_comps < 1:
        raise SystemExit(f"cannot compute PCA of {len(obs_names)} cells x {len(var_names)} genes")
    if n_comps < args.n_comps:
        log.warning("%d components requested, %d possible: computing %d", args.n_comps, n_comps, n_comps)

    adata = ad.AnnData(X=matrix)
    del matrix
    options = {"n_comps": n_comps, "zero_center": not args.no_zero_center, "svd_solver": args.svd_solver}
    gpu_init()
    import rapids_singlecell as rsc

    # rapids-singlecell's sparse PCA refuses genes with no stored value. They add nothing to the components: leave
    # them out, and rapids-singlecell gives them zero loadings.
    expressed = np.ones(adata.n_vars, dtype=bool)
    if sp.issparse(adata.X):
        expressed = np.bincount(adata.X.tocsr().indices, minlength=adata.n_vars) > 0
    if not expressed.all():
        log.info("%d genes without a stored value left out of the PCA", int((~expressed).sum()))
    rsc.get.anndata_to_GPU(adata)
    if args.scale:
        rsc.pp.scale(adata, zero_center=True, max_value=args.scale_max_value)
    rsc.pp.pca(adata, mask_var=None if expressed.all() else expressed, rng=args.seed, **options)

    info = adata.uns["pca"]
    slim = ad.AnnData(
        obs=pd.DataFrame(index=obs_names),
        var=pd.DataFrame(index=var_names),
        obsm={"X_pca": np.asarray(to_cpu(adata.obsm["X_pca"]), dtype=np.float32)},
        varm={"PCs": np.asarray(to_cpu(adata.varm["PCs"]), dtype=np.float32)},
        uns={"pca": {"variance": np.asarray(to_cpu(info["variance"])),
                     "variance_ratio": np.asarray(to_cpu(info["variance_ratio"]))}},
    )
    slim.write_h5ad(f"{args.prefix}.pca.h5ad")

    params = {"matrix_key": args.matrix_key, **options, "scale": args.scale, "scale_max_value": args.scale_max_value, "seed": args.seed}
    summary = {
        "step": "pca",
        "key": "X_pca",
        "n_obs": int(slim.n_obs),
        "n_dims": int(slim.obsm["X_pca"].shape[1]),
        "n_vars": int(len(var_names)),
        "variance_ratio_sum": float(np.sum(slim.uns["pca"]["variance_ratio"])),
        "params": params,
        "device": "gpu",
        "versions": versions("anndata", "rapids-singlecell-cu12", "cupy-cuda12x"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.pca.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
