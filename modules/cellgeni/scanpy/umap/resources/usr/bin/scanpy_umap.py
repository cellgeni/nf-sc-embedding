#!/usr/bin/env python3
"""A two-dimensional UMAP of an embedding: a kNN graph on the embedding, then UMAP.

Reads obsm[--key] of a slim embedding (the first obsm entry without --key) and writes <prefix>.umap.h5ad, a slim
object with the cell names and obsm['X_umap'], and <prefix>.umap.json, a summary. Only the embedding is read, never a
count matrix. scanpy on CPU, rapids-singlecell with --gpu.
"""

import argparse
import importlib.metadata
import json
import logging
import platform
import sys
import time

log = logging.getLogger("umap")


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
    parser.add_argument("--embedding", required=True, help="slim embedding object")
    parser.add_argument("--key", help="obsm key of the embedding (default: the first one)")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--n-neighbors", type=int, default=15)
    parser.add_argument("--metric", default="euclidean")
    parser.add_argument("--min-dist", type=float, default=0.5)
    parser.add_argument("--seed", type=int, default=4)
    parser.add_argument("--gpu", action="store_true", help="compute on the GPU")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    start = time.time()

    import anndata as ad
    import numpy as np
    import pandas as pd

    source = ad.read_h5ad(args.embedding)
    key = args.key or next(iter(source.obsm.keys()), None)
    if key not in source.obsm:
        raise SystemExit(f"no obsm['{key}'] in {args.embedding}")
    adata = ad.AnnData(obs=pd.DataFrame(index=source.obs_names),
                       obsm={"rep": np.asarray(source.obsm[key], dtype=np.float32)})
    n_neighbors = min(args.n_neighbors, adata.n_obs - 1)
    if args.gpu:
        gpu_init()
        import rapids_singlecell as rsc

        rsc.pp.neighbors(adata, use_rep="rep", n_neighbors=n_neighbors, metric=args.metric, random_state=args.seed)
        rsc.tl.umap(adata, min_dist=args.min_dist, random_state=args.seed)
    else:
        import scanpy as sc

        sc.pp.neighbors(adata, use_rep="rep", n_neighbors=n_neighbors, metric=args.metric, random_state=args.seed)
        sc.tl.umap(adata, min_dist=args.min_dist, random_state=args.seed)

    slim = ad.AnnData(obs=pd.DataFrame(index=adata.obs_names),
                      obsm={"X_umap": np.asarray(to_cpu(adata.obsm["X_umap"]), dtype=np.float32)})
    slim.write_h5ad(f"{args.prefix}.umap.h5ad")
    summary = {
        "step": "umap",
        "key": "X_umap",
        "source_key": key,
        "n_obs": int(slim.n_obs),
        "params": {"n_neighbors": n_neighbors, "metric": args.metric, "min_dist": args.min_dist, "seed": args.seed},
        "device": "gpu" if args.gpu else "cpu",
        "versions": versions("anndata", "scanpy", "umap-learn", "rapids-singlecell-cu12"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.umap.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
