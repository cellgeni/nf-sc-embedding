#!/usr/bin/env python3
"""scib-metrics scores of one embedding: bio conservation (needs cell labels, --label-key) and batch correction
(needs --batch-key with at least two batches).

Inputs: the dataset object (only its obs is read), the run's slim embedding (--embedding, --key) and, for
pcr_comparison, an unintegrated baseline embedding of the same cells (--baseline, --baseline-key). Everything is
matched by cell name.

Which cells and metrics:
- the cells with a label (a value in --label-key that is neither missing nor blank) get every metric;
- if those cells are all in one batch, they get the bio-conservation metrics only (so does a dataset without the
  --batch-key column, which counts as one batch);
- if no cell has a label (or the column is missing), every cell gets the label-free metrics: iLISI, kBET over all
  cells ("KBET (global)"; scib-metrics' "KBET" is per label) and pcr_comparison.

--fraction keeps that fraction of those cells, stratified by label (by batch without labels) and seeded, so every run
of a dataset is scored on the same cells; the JSON summary records a digest of them for the collect step to check,
and how many cells had a label (n_labelled).

pcr_comparison runs in its own pass after the other metrics: on a GPU it needs one contiguous cells x batches block,
which fails on memory fragmented by the earlier metrics (tic-4101). With --gpu, jax must actually be on the GPU:
a silent CPU fallback fails the task instead.

Writes <prefix>.scib.csv (long: run, metric, type, value) and <prefix>.scib.json (cells, timings, jax backend).
"""

import argparse
import dataclasses
import hashlib
import importlib.metadata
import json
import logging
import os
import platform
import sys
import time

log = logging.getLogger("scib")


def versions(*packages):
    found = {"python": platform.python_version()}
    for package in packages:
        try:
            found[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            pass
    return found


def read_slim(path, key):
    import anndata as ad
    import numpy as np

    slim = ad.read_h5ad(path)
    key = key or next(iter(slim.obsm.keys()), None)
    if key not in slim.obsm:
        raise SystemExit(f"no obsm['{key}'] in {path}")
    return slim.obs_names, np.asarray(slim.obsm[key], dtype=np.float32)


def has_label(obs, label_key):
    """Which cells have a label: a value that is neither missing nor blank (none, without the column)."""
    import numpy as np

    if label_key not in obs:
        return np.zeros(len(obs), dtype=bool)
    labels = obs[label_key]
    return (labels.notna() & (labels.astype(str).str.strip() != "")).to_numpy()


def neighbors(X, k, how, n_jobs):
    """k nearest neighbours as scib-metrics' Benchmarker computes them (pynndescent, or jax on the metrics' device)."""
    if how == "jax":
        from scib_metrics.nearest_neighbors import jax_approx_min_k

        return jax_approx_min_k(X, k)
    from scib_metrics.nearest_neighbors import pynndescent

    return pynndescent(X, n_neighbors=k, random_state=0, n_jobs=n_jobs)


def stratified(labels, fraction, seed):
    """Positions of a seeded, label-stratified sample of `fraction` of the cells (at least one per label)."""
    import numpy as np

    if fraction >= 1:
        return np.arange(len(labels))
    rng = np.random.default_rng(seed)
    keep = []
    for _, positions in labels.groupby(labels, observed=True).indices.items():
        n = max(1, int(round(len(positions) * fraction)))
        keep.append(rng.choice(positions, size=min(n, len(positions)), replace=False))
    return np.sort(np.concatenate(keep))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--adata", required=True, help="dataset object; only obs is read")
    parser.add_argument("--embedding", required=True, help="the run's slim embedding")
    parser.add_argument("--key", help="obsm key of the embedding (default: the first one)")
    parser.add_argument("--baseline", help="slim unintegrated embedding for pcr_comparison")
    parser.add_argument("--baseline-key", help="obsm key of the baseline (default: the first one)")
    parser.add_argument("--name", required=True, help="run name, as it appears in the scores")
    parser.add_argument("--batch-key", required=True)
    parser.add_argument("--label-key", required=True)
    parser.add_argument("--fraction", type=float, default=1.0, help="fraction of cells to score (stratified)")
    parser.add_argument("--seed", type=int, default=4)
    parser.add_argument("--neighbors", choices=["pynndescent", "jax"], default="pynndescent",
                        help="kNN backend: pynndescent (CPU) or jax_approx_min_k (on the metrics' device)")
    parser.add_argument("--n-jobs", type=int, default=1)
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--gpu", action="store_true", help="run the metrics on the GPU (jax)")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    start = time.time()

    # jax reads these at import: no up-front grab of 75% of the card, and no CUDA probing on CPU runs
    os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
    if not args.gpu:
        os.environ["JAX_PLATFORMS"] = "cpu"
    import jax

    backend = jax.default_backend()
    if args.gpu and backend == "cpu":
        raise SystemExit(f"--gpu was given but jax bound to the CPU ({jax.devices()}): no usable GPU")
    log.info("jax %s on %s", jax.__version__, backend)

    import anndata as ad
    import numpy as np
    import pandas as pd
    import scib_metrics
    from anndata.io import read_elem
    from scib_metrics.benchmark import BatchCorrection, Benchmarker, BioConservation

    if str(args.adata).rstrip("/").endswith(".zarr") or os.path.isdir(args.adata):
        import zarr

        obs = read_elem(zarr.open(str(args.adata), mode="r")["obs"])
    else:
        import h5py

        with h5py.File(args.adata, "r") as handle:
            obs = read_elem(handle["obs"])
    if args.batch_key not in obs:
        log.warning("no obs column %s in the dataset: its cells count as one batch", args.batch_key)
        obs[args.batch_key] = "all"
    names, embedding = read_slim(args.embedding, args.key)
    missing = names.difference(obs.index)
    if len(missing):
        raise SystemExit(f"{len(missing)} cells of the embedding are not in the dataset (e.g. {missing[0]})")
    obs = obs.loc[names, [k for k in (args.batch_key, args.label_key) if k in obs]]
    labelled = has_label(obs, args.label_key)
    n_labelled = int(labelled.sum())
    obs = obs.astype(str).astype("category")
    baseline = None
    if args.baseline:
        base_names, base_values = read_slim(args.baseline, args.baseline_key)
        if not base_names.equals(names):
            if set(base_names) != set(names):
                raise SystemExit("the baseline embedding holds other cells than the run's")
            base_values = base_values[pd.Index(base_names).get_indexer(names)]
        baseline = base_values

    if n_labelled:
        if n_labelled < len(names):
            log.info("%d of %d cells have a label in %s: scoring those", n_labelled, len(names), args.label_key)
        obs, embedding = obs[labelled], embedding[labelled]
        baseline = baseline[labelled] if baseline is not None else None
        strata = obs[args.label_key]
    else:
        log.warning("no cell has a label in %s: label-free metrics only (iLISI, KBET (global), PCR comparison)",
                    args.label_key)
        strata = obs[args.batch_key]
    keep = stratified(strata, args.fraction, args.seed)
    obs = obs.iloc[keep].apply(lambda column: column.cat.remove_unused_categories())
    embedding = embedding[keep]
    if baseline is not None:
        baseline = baseline[keep]
    n_batches = obs[args.batch_key].nunique()
    metrics = "all" if n_labelled else "label-free"
    if n_batches < 2:
        if not n_labelled:
            raise SystemExit(f"{n_batches} batch in {args.batch_key} and no labels: nothing to score")
        log.warning("the labelled cells are all in one batch (%s): bio-conservation metrics only", args.batch_key)
        metrics = "bio conservation"
    n_labels = int(obs[args.label_key].nunique()) if n_labelled else 0
    digest = hashlib.sha256("\n".join(obs.index).encode()).hexdigest()
    log.info("%d cells, %d batches, %d labels: %s metrics", len(obs), n_batches, n_labels, metrics)

    timings = {}
    rows = []
    if n_labelled:
        adata = ad.AnnData(obs=obs, obsm={"X_run": embedding} | ({"X_pre": baseline} if baseline is not None else {}))
        no_pcr = BatchCorrection(**{f.name: f.name != "pcr_comparison" and getattr(BatchCorrection(), f.name)
                                    for f in dataclasses.fields(BatchCorrection)})
        bm = Benchmarker(
            adata, batch_key=args.batch_key, label_key=args.label_key, embedding_obsm_keys=["X_run"],
            # without a baseline, scib-metrics would compute a PCA of X, which a slim object does not have; the
            # pre-integrated embedding serves pcr_comparison only, which is off then
            pre_integrated_embedding_obsm_key="X_pre" if baseline is not None else "X_run",
            bio_conservation_metrics=BioConservation(),
            batch_correction_metrics=no_pcr if n_batches > 1 else None, n_jobs=args.n_jobs,
        )
        t0 = time.time()
        bm.prepare(neighbor_computer=lambda X, k: neighbors(X, k, args.neighbors, args.n_jobs))
        timings["prepare_s"] = round(time.time() - t0, 1)
        t0 = time.time()
        bm.benchmark()
        timings["metrics_s"] = round(time.time() - t0, 1)
        results = bm.get_results(min_max_scale=False)
        types = results.loc["Metric Type"]
        values = results.loc["X_run"]
        rows = [
            {"run": args.name, "metric": metric, "type": types[metric], "value": float(values[metric])}
            for metric in results.columns
            if types[metric] in ("Bio conservation", "Batch correction")
        ]
    else:
        batches = obs[args.batch_key].to_numpy()
        t0 = time.time()
        knn = neighbors(embedding, 90, args.neighbors, args.n_jobs)  # as the Benchmarker: 90 for iLISI, 50 for kBET
        timings["prepare_s"] = round(time.time() - t0, 1)
        t0 = time.time()
        rows = [
            {"run": args.name, "metric": "iLISI", "type": "Batch correction",
             "value": float(scib_metrics.ilisi_knn(knn, batches))},
            {"run": args.name, "metric": "KBET (global)", "type": "Batch correction",
             "value": float(scib_metrics.kbet(knn.subset_neighbors(n=50), batches)[0])},
        ]
        timings["metrics_s"] = round(time.time() - t0, 1)
    if baseline is not None and n_batches > 1:
        t0 = time.time()
        pcr = scib_metrics.pcr_comparison(baseline, embedding, obs[args.batch_key].cat.codes.to_numpy(),
                                          scale=True, categorical=True)
        timings["pcr_comparison_s"] = round(time.time() - t0, 1)
        rows.append({"run": args.name, "metric": "PCR comparison", "type": "Batch correction", "value": float(pcr)})
    pd.DataFrame(rows).to_csv(f"{args.prefix}.scib.csv", index=False)

    summary = {
        "run": args.name,
        "n_cells": int(len(obs)),
        "fraction": args.fraction,
        "seed": args.seed,
        "cells_sha256": digest,
        "n_labelled": n_labelled,
        "metrics": metrics,
        "n_batches": int(n_batches),
        "n_labels": n_labels,
        "neighbors": args.neighbors,
        "jax_backend": backend,
        "jax_devices": [str(d) for d in jax.devices()],
        "timings": timings,
        "versions": versions("scib-metrics", "jax", "jaxlib", "anndata", "scanpy"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.scib.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
