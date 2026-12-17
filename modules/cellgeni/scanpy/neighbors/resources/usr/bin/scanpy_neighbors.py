#!/usr/bin/env python3
"""The k-nearest-neighbour graph of an embedding, by exact search.

Reads obsm[--key] of a slim embedding (the first obsm entry without --key) and writes <prefix>.neighbors.h5ad, a slim
object with the cell names, obsp['connectivities'] and obsp['distances'] (float32 CSR) and uns['neighbors'], as
scanpy's neighbors writes them, and <prefix>.neighbors.json, a summary. Only the embedding is read.

The search is exact on both engines, so they give the same graph: scikit-learn's on CPU (scanpy's own choice above
4,096 cells is pynndescent, which is approximate and depends on its seed) and rapids-singlecell's brute force with
--gpu. Connectivities use UMAP's kernel.
"""

import argparse
import importlib.metadata
import json
import logging
import platform
import sys
import time

log = logging.getLogger("neighbors")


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


def without_diagonal(matrix):
    """float32 CSR without each cell's entry for itself: rapids-singlecell keeps the cell as its own neighbour in the
    distances, at 0, where scanpy leaves it out. Other zero distances (identical cells) stay."""
    import numpy as np
    import scipy.sparse as sp

    coo = sp.coo_matrix(matrix)
    keep = coo.row != coo.col
    return sp.csr_matrix((coo.data[keep].astype(np.float32), (coo.row[keep], coo.col[keep])), shape=coo.shape)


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
    parser.add_argument("--n-neighbors", type=int, default=15, help="neighbours per cell, the cell itself included")
    parser.add_argument("--metric", default="euclidean")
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
    embedding = np.asarray(source.obsm[key], dtype=np.float32)
    if np.isnan(embedding).any():
        raise SystemExit(f"obsm['{key}'] has missing values: every cell needs an embedding")
    adata = ad.AnnData(obs=pd.DataFrame(index=source.obs_names), obsm={"rep": embedding})
    n_neighbors = min(args.n_neighbors, adata.n_obs - 1)
    if n_neighbors < args.n_neighbors:
        log.warning("%d cells: %d neighbours instead of %d", adata.n_obs, n_neighbors, args.n_neighbors)
    if args.gpu:
        gpu_init()
        import rapids_singlecell as rsc

        rsc.pp.neighbors(adata, use_rep="rep", n_neighbors=n_neighbors, metric=args.metric, algorithm="brute")
        search = "brute (rapids-singlecell)"
    else:
        import scanpy as sc

        sc.pp.neighbors(adata, use_rep="rep", n_neighbors=n_neighbors, metric=args.metric, transformer="sklearn")
        search = "sklearn"

    params = {"n_neighbors": n_neighbors, "method": "umap", "metric": args.metric, "use_rep": key}
    slim = ad.AnnData(
        obs=pd.DataFrame(index=adata.obs_names),
        obsp={name: without_diagonal(to_cpu(adata.obsp[name])) for name in ("connectivities", "distances")},
        uns={"neighbors": {"connectivities_key": "connectivities", "distances_key": "distances", "params": params}},
    )
    slim.write_h5ad(f"{args.prefix}.neighbors.h5ad")
    summary = {
        "step": "neighbors",
        "source_key": key,
        "n_obs": int(slim.n_obs),
        "params": {"n_neighbors": n_neighbors, "metric": args.metric, "method": "umap", "search": search},
        "device": "gpu" if args.gpu else "cpu",
        "versions": versions("anndata", "scanpy", "scikit-learn", "rapids-singlecell-cu12"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.neighbors.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
