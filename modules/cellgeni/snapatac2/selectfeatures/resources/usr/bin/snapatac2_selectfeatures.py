#!/usr/bin/env python3
"""Select informative ATAC features (peaks or tiles) with snapATAC2's select_features.

Writes <prefix>.selectfeatures.h5ad, a feature mask: every feature of the input, in its order, with var['selected'] and
var['count'] (no cells, so it stays small). With --subset, the selected features of the input instead: their values
as float32 CSR, the cell names and var['count']. Also <prefix>.selectfeatures.json, a summary. Features are ranked by
their total value (accessibility, for counts) after the lower and upper quantile filters; features without values are
never selected. --whitelist/--blacklist take BED files and need region names (chr:start-end) as var names. Values come
from --counts-key (X, layers/<name> or raw/X): counts, or a normalised matrix with --subset.

Features whose totals tie at a cut (common with integer counts) are ranked by their position in var, later first, the
same on every host: snapATAC2 2.10 ranks with NumPy's default sort, whose order of ties depends on the CPU
(scverse/SnapATAC2#531), so this script gives it a stable sort (most_accessible) until a release fixes it.
"""

import argparse
import importlib.metadata
import json
import logging
import os
import platform
import sys
import time

log = logging.getLogger("selectfeatures")


def open_store(path):
    if str(path).rstrip("/").endswith(".zarr") or os.path.isdir(path):
        import zarr

        return zarr.open(str(path), mode="r")
    import h5py

    return h5py.File(path, "r")


def versions(*packages):
    found = {"python": platform.python_version()}
    for package in packages:
        try:
            found[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            pass
    return found


def most_accessible(feature_count, filter_lower_quantile, filter_upper_quantile, total_features):
    """snapATAC2 2.10's _find_most_accessible_features with a stable sort, otherwise line for line: of the features
    with a positive total, drops the lowest and highest quantiles, then returns the indices of the total_features
    highest. Ties are ranked by position in var (later is higher), so the result is the same on every host."""
    import numpy as np

    idx = np.argsort(feature_count, kind="stable")
    for i in range(idx.size):
        if feature_count[idx[i]] > 0:
            break
    idx = idx[i:]
    n = idx.size
    idx = idx[int(filter_lower_quantile * n):n - int(filter_upper_quantile * n)]
    return idx[::-1][:total_features]


def use_stable_ranking():
    """Makes snap.pp.select_features rank with most_accessible."""
    from snapatac2.preprocessing import _basic

    if not hasattr(_basic, "_find_most_accessible_features"):
        raise SystemExit("snapATAC2 has no preprocessing._basic._find_most_accessible_features any more: check whether "
                         "scverse/SnapATAC2#531 is fixed and drop most_accessible")
    _basic._find_most_accessible_features = most_accessible


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--adata", required=True, help="dataset object (.h5ad or .zarr)")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--counts-key", default="X", help="element with the counts: X, layers/<name> or raw/X")
    parser.add_argument("--n-features", type=int, default=100000)
    parser.add_argument("--filter-lower-quantile", type=float, default=0.005)
    parser.add_argument("--filter-upper-quantile", type=float, default=0.005)
    parser.add_argument("--whitelist", help="BED file of regions to keep")
    parser.add_argument("--blacklist", help="BED file of regions to drop")
    parser.add_argument("--subset", action="store_true", help="write the selected features of the input, not a mask")
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    start = time.time()

    import anndata as ad
    import pandas as pd
    import scipy.sparse as sp
    import snapatac2 as snap
    from anndata.io import read_elem

    store = open_store(args.adata)
    try:
        if args.counts_key not in store:
            raise SystemExit(f"no element {args.counts_key} in the input")
        obs_group, var_group = store["obs"], store["var"]
        obs_names = pd.Index(read_elem(obs_group[obs_group.attrs["_index"]]))
        var_names = pd.Index(read_elem(var_group[var_group.attrs["_index"]]))
        counts = read_elem(store[args.counts_key])
    finally:
        if hasattr(store, "close"):
            store.close()
    # snapATAC2's Rust backend takes CSR only (AGENTS.md); real ATAC files are often stored CSC
    counts = sp.csr_matrix(counts) if not sp.issparse(counts) or counts.format != "csr" else counts
    adata = ad.AnnData(X=counts, var=pd.DataFrame(index=var_names))
    options = {
        "n_features": args.n_features,
        "filter_lower_quantile": args.filter_lower_quantile,
        "filter_upper_quantile": args.filter_upper_quantile,
        "whitelist": args.whitelist,
        "blacklist": args.blacklist,
        "max_iter": 1,
    }
    use_stable_ranking()
    snap.pp.select_features(adata, inplace=True, n_jobs=args.threads, verbose=False, **options)
    selected = adata.var["selected"].to_numpy(dtype=bool)
    if selected.sum() < 2:
        raise SystemExit(f"only {int(selected.sum())} features selected: lower the quantile filters")

    count = adata.var["count"].to_numpy()
    if args.subset:
        out = ad.AnnData(X=sp.csr_matrix(counts[:, selected], dtype="float32"), obs=pd.DataFrame(index=obs_names),
                         var=pd.DataFrame({"count": count[selected]}, index=var_names[selected]))
    else:
        out = ad.AnnData(obs=pd.DataFrame(index=pd.Index([], dtype=str)),
                         var=pd.DataFrame({"selected": selected, "count": count}, index=var_names))
    out.write_h5ad(f"{args.prefix}.selectfeatures.h5ad")
    summary = {
        "step": "selectfeatures",
        "n_vars": int(len(var_names)),
        "n_selected": int(selected.sum()),
        "params": {k: v for k, v in options.items() if k != "max_iter"} | {"counts_key": args.counts_key,
                                                                               "subset": args.subset},
        "device": "cpu",
        "versions": versions("anndata", "snapatac2"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.selectfeatures.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    log.info("selected %d of %d features", selected.sum(), len(var_names))
    return 0


if __name__ == "__main__":
    sys.exit(main())
