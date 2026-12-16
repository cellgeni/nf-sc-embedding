#!/usr/bin/env python3
"""Principal components of a prepared RNA object (X log-normalised, highly variable genes only).

Writes <prefix>.pca.h5ad, a slim embedding: the cell names, obsm['X_pca'], the genes with varm['PCs'] and
uns['pca'] (variance, variance ratio). Also <prefix>.pca.json, a summary. scanpy on CPU, rapids-singlecell with
--gpu. --scale scales each gene to unit variance in memory first (as sc.pp.scale, clipped at --scale-max-value).
On the GPU, genes with no stored value are left out (rapids-singlecell refuses them) and get zero loadings.
"""

import argparse
import importlib.metadata
import json
import logging
import platform
import sys
import time

log = logging.getLogger("pca")


def gpu_init():
    import cupy
    import rmm
    from rmm.allocators.cupy import rmm_cupy_allocator

    if cupy.cuda.runtime.getDeviceCount() < 1:
        raise SystemExit("--gpu was given but no GPU is visible")
    rmm.reinitialize(managed_memory=True, pool_allocator=False)
    cupy.cuda.set_allocator(rmm_cupy_allocator)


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
    parser.add_argument("--adata", required=True, help="prepared object from scanpy/preprocess")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--n-comps", type=int, default=50)
    parser.add_argument("--no-zero-center", action="store_true", help="truncated SVD of the uncentred matrix")
    parser.add_argument("--svd-solver", help="solver name as scanpy/rapids-singlecell know it (default: theirs)")
    parser.add_argument("--scale", action="store_true", help="scale each gene to unit variance first")
    parser.add_argument("--scale-max-value", type=float, help="clip scaled values (with --scale)")
    parser.add_argument("--seed", type=int, default=4)
    parser.add_argument("--gpu", action="store_true", help="compute on the GPU")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    start = time.time()

    import anndata as ad
    import numpy as np
    import pandas as pd

    prepared = ad.read_h5ad(args.adata)
    n_comps = min(args.n_comps, prepared.n_obs - 1, prepared.n_vars - 1)
    if n_comps < 1:
        raise SystemExit(f"cannot compute PCA of {prepared.n_obs} cells x {prepared.n_vars} genes")
    if n_comps < args.n_comps:
        log.warning("%d components requested, %d possible: computing %d", args.n_comps, n_comps, n_comps)

    adata = ad.AnnData(X=prepared.X.astype(np.float32))
    options = {"n_comps": n_comps, "zero_center": not args.no_zero_center, "svd_solver": args.svd_solver}
    if args.gpu:
        gpu_init()
        import rapids_singlecell as rsc
        import scipy.sparse as sp

        # rapids-singlecell's sparse PCA refuses genes with no stored value. They add nothing to the components:
        # leave them out, and rapids-singlecell gives them zero loadings.
        expressed = np.ones(adata.n_vars, dtype=bool)
        if sp.issparse(adata.X):
            expressed = np.bincount(adata.X.tocsr().indices, minlength=adata.n_vars) > 0
        if not expressed.all():
            log.info("%d genes without a stored value left out of the GPU PCA", int((~expressed).sum()))
        rsc.get.anndata_to_GPU(adata)
        if args.scale:
            rsc.pp.scale(adata, zero_center=True, max_value=args.scale_max_value)
        rsc.pp.pca(adata, mask_var=None if expressed.all() else expressed, rng=args.seed, **options)
    else:
        import scanpy as sc

        if args.scale:
            sc.pp.scale(adata, zero_center=True, max_value=args.scale_max_value)
        sc.pp.pca(adata, mask_var=None, random_state=args.seed, **options)

    info = adata.uns["pca"]
    slim = ad.AnnData(
        obs=pd.DataFrame(index=prepared.obs_names),
        var=pd.DataFrame(index=prepared.var_names),
        obsm={"X_pca": np.asarray(to_cpu(adata.obsm["X_pca"]), dtype=np.float32)},
        varm={"PCs": np.asarray(to_cpu(adata.varm["PCs"]), dtype=np.float32)},
        uns={"pca": {"variance": np.asarray(to_cpu(info["variance"])),
                     "variance_ratio": np.asarray(to_cpu(info["variance_ratio"]))}},
    )
    slim.write_h5ad(f"{args.prefix}.pca.h5ad")

    params = {**options, "scale": args.scale, "scale_max_value": args.scale_max_value, "seed": args.seed}
    summary = {
        "step": "pca",
        "key": "X_pca",
        "n_obs": int(slim.n_obs),
        "n_dims": int(slim.obsm["X_pca"].shape[1]),
        "n_vars": int(prepared.n_vars),
        "variance_ratio_sum": float(np.sum(slim.uns["pca"]["variance_ratio"])),
        "params": params,
        "device": "gpu" if args.gpu else "cpu",
        "versions": versions("anndata", "scanpy", "rapids-singlecell-cu12"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.pca.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
