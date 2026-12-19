#!/usr/bin/env python3
"""Harmony: corrects an embedding (normally a PCA or LSI) for a batch column, moving cells within soft clusters so
that each cluster mixes the batches (harmonypy, the C++ port, on CPU).

The embedding is obsm[--key] of --embedding (a slim object: cell names and obsm); the batch column is --batch-key of
--adata's obs, matched by cell name. Every cell needs a batch, and the column needs two or more values. --theta is
the diversity penalty (higher mixes batches more), --max-iter the maximum number of Harmony iterations, and --seed
the seed of its k-means initialisation; the ridge penalty is estimated in each cluster (harmonypy's default, as R's
harmony 1.x).

Writes <prefix>.harmony.h5ad, a slim embedding: the cell names and obsm['X_harmony'] (float32, as many dimensions
as the input), and <prefix>.harmony.json, a summary. cellgeni/rapidssinglecell/harmony is the GPU counterpart, with
the same options and outputs.
"""

import argparse
import importlib.metadata
import json
import logging
import os
import platform
import sys
import time

log = logging.getLogger("harmony")


def open_store(path):
    if str(path).rstrip("/").endswith(".zarr") or os.path.isdir(path):
        import zarr

        return zarr.open(str(path), mode="r")
    import h5py

    return h5py.File(path, "r")


def read_embedding(path, key):
    """Cell names and obsm[key] (the first obsm entry without a key) of a slim object."""
    import anndata as ad
    import numpy as np

    slim = ad.read_h5ad(path)
    if not slim.obsm:
        raise SystemExit(f"{path} has no obsm entry")
    key = key or next(iter(slim.obsm))
    if key not in slim.obsm:
        raise SystemExit(f"no obsm entry {key} in {path} (it has {', '.join(slim.obsm)})")
    return slim.obs_names, key, np.asarray(slim.obsm[key], dtype=np.float64)


def read_batches(path, batch_key, names):
    """The batch column of the object's obs, in the embedding's cell order."""
    from anndata.io import read_elem

    store = open_store(path)
    try:
        obs = read_elem(store["obs"])
    finally:
        if hasattr(store, "close"):
            store.close()
    if batch_key not in obs:
        raise SystemExit(f"no obs column {batch_key} in the dataset")
    if not names.isin(obs.index).all():
        raise SystemExit("the embedding holds cells the dataset does not")
    batches = obs.loc[names, batch_key]
    if batches.isna().any():
        raise SystemExit(f"{int(batches.isna().sum())} cells have no value in {batch_key}")
    batches = batches.astype(str)
    if batches.nunique() < 2:
        raise SystemExit(f"one batch in {batch_key} ({batches.iloc[0]}): Harmony needs two or more")
    return batches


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
    parser.add_argument("--adata", required=True, help="the dataset (.h5ad or .zarr), for its batch column")
    parser.add_argument("--embedding", required=True, help="slim embedding to correct")
    parser.add_argument("--key", help="obsm key of the embedding (default: its first entry)")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--batch-key", required=True, help="obs column to correct for")
    parser.add_argument("--theta", type=float, default=2.0, help="diversity penalty")
    parser.add_argument("--max-iter", type=int, default=10, help="maximum Harmony iterations")
    parser.add_argument("--seed", type=int, default=4)
    parser.add_argument("--n-jobs", type=int, default=1)
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    start = time.time()

    import anndata as ad
    import numpy as np
    import pandas as pd

    names, key, values = read_embedding(args.embedding, args.key)
    batches = read_batches(args.adata, args.batch_key, names)
    log.info("Harmony on %s: %d cells x %d dimensions, %d batches in %s", key, *values.shape, batches.nunique(),
             args.batch_key)

    import harmonypy

    result = harmonypy.run_harmony(values, pd.DataFrame({"batch": batches.to_numpy()}), ["batch"], theta=args.theta,
                                   max_iter_harmony=args.max_iter, random_state=args.seed, ncores=args.n_jobs,
                                   verbose=False)
    corrected = np.asarray(result.Z_corr, dtype=np.float32)
    if corrected.shape != values.shape:
        raise SystemExit(f"harmonypy returned {corrected.shape}, expected {values.shape}")
    slim = ad.AnnData(obs=pd.DataFrame(index=names), obsm={"X_harmony": corrected})
    slim.write_h5ad(f"{args.prefix}.harmony.h5ad")

    summary = {
        "step": "harmony",
        "key": "X_harmony",
        "input_key": key,
        "n_obs": int(slim.n_obs),
        "n_dims": int(corrected.shape[1]),
        "n_batches": int(batches.nunique()),
        "iterations": len(result.objective_harmony),
        "finite": bool(np.isfinite(corrected).all()),
        "params": {"batch_key": args.batch_key, "theta": args.theta, "max_iter": args.max_iter, "seed": args.seed},
        "device": "cpu",
        "versions": versions("anndata", "harmonypy"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.harmony.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
