#!/usr/bin/env python3
"""A two-dimensional UMAP of an embedding on its k-nearest-neighbour graph.

Reads obsm[--key] of a slim embedding (the first obsm entry without --key) and the graph in --neighbors (a slim object
with obsp['connectivities'], obsp['distances'] and uns['neighbors'], as scanpy's neighbors writes them), matched to
the embedding by cell name, and writes <prefix>.umap.h5ad, a slim object with the cell names and obsm['X_umap'], and
<prefix>.umap.json, a summary. Only the embedding and the graph are read. scanpy on CPU, rapids-singlecell with --gpu.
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
    parser.add_argument("--neighbors", required=True, help="slim object with the embedding's kNN graph")
    parser.add_argument("--prefix", required=True, help="output name prefix")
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
    graph = ad.read_h5ad(args.neighbors)
    if "neighbors" not in graph.uns or not {"connectivities", "distances"} <= set(graph.obsp.keys()):
        raise SystemExit(f"{args.neighbors} has no kNN graph (obsp connectivities and distances, uns['neighbors'])")
    if set(graph.obs_names) != set(source.obs_names):
        raise SystemExit(f"the graph in {args.neighbors} holds other cells than the embedding")
    order = graph.obs_names.get_indexer(source.obs_names)
    params = dict(graph.uns["neighbors"]["params"], use_rep="rep")
    adata = ad.AnnData(
        obs=pd.DataFrame(index=source.obs_names),
        obsm={"rep": np.asarray(source.obsm[key], dtype=np.float32)},
        obsp={name: graph.obsp[name].tocsr()[order][:, order] for name in ("connectivities", "distances")},
        uns={"neighbors": {"connectivities_key": "connectivities", "distances_key": "distances", "params": params}},
    )
    if args.gpu:
        gpu_init()
        import rapids_singlecell as rsc

        rsc.tl.umap(adata, min_dist=args.min_dist, random_state=args.seed)
    else:
        import scanpy as sc

        sc.tl.umap(adata, min_dist=args.min_dist, random_state=args.seed)

    slim = ad.AnnData(obs=pd.DataFrame(index=adata.obs_names),
                      obsm={"X_umap": np.asarray(to_cpu(adata.obsm["X_umap"]), dtype=np.float32)})
    slim.write_h5ad(f"{args.prefix}.umap.h5ad")
    summary = {
        "step": "umap",
        "key": "X_umap",
        "source_key": key,
        "n_obs": int(slim.n_obs),
        "params": {"n_neighbors": int(params["n_neighbors"]), "min_dist": args.min_dist, "seed": args.seed},
        "device": "gpu" if args.gpu else "cpu",
        "versions": versions("anndata", "scanpy", "umap-learn", "rapids-singlecell-cu12"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.umap.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
