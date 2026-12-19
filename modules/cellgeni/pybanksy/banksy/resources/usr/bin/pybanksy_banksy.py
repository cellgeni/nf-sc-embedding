#!/usr/bin/env python3
"""BANKSY (Singhal et al. 2024): each cell's expression beside the mean expression of its spatial neighbours and a
gradient of it across them (the azimuthal Gabor filter), each block z-scored and weighted by --lambda (the
neighbourhood's share), then principal components of the whole: an embedding that places cells by what they are and
where they are. pybanksy, on CPU.

The matrix is --matrix-key of --adata (X, layers/<name> or raw/X): normally the log-normalised genes of the step before
it, limited to var['selected'] of --selected (a feature mask, matched by name) when given. The cells' coordinates are
obsm[--spatial-key] of --coordinates (the counts object; two or more columns, the first two used), aligned by cell
name, and their slices its --slice-key column. pybanksy finds neighbours among all the cells it is given, so each
slice is moved clear of the others first: a cell's neighbours are always cells of its own slice, whose coordinate
frame is its own. A missing slice column makes the dataset one slice (a single sample has no sample column).

BANKSY's matrices are dense: memory grows with cells x genes x 8 bytes, several times over.

Writes <prefix>.banksy.h5ad, a slim embedding: the cell names and obsm['X_banksy'] (float32), and <prefix>.banksy.json,
a summary.
"""

import argparse
import contextlib
import importlib.metadata
import io
import json
import logging
import os
import platform
import sys
import time

log = logging.getLogger("banksy")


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
    """Cell names, gene names and the matrix at key (float64, dense), limited to the mask's genes."""
    import anndata as ad
    import numpy as np
    import scipy.sparse as sp
    from anndata.io import read_elem

    store = open_store(path)
    try:
        if key not in store:
            raise SystemExit(f"no element {key} in the input")
        obs_names = read_index(store, "obs")
        var_names = read_index(store, "raw/var" if key == "raw/X" else "var")
        matrix = read_elem(store[key])
    finally:
        if hasattr(store, "close"):
            store.close()
    if obs_names.has_duplicates:
        raise SystemExit(f"{path} has duplicate cell names")
    if selected:
        selection = ad.read_h5ad(selected).var["selected"]
        if set(selection.index) != set(var_names):
            raise SystemExit("the feature mask was made for other genes than this object's")
        mask = selection.reindex(var_names).to_numpy(dtype=bool)
        matrix, var_names = matrix[:, np.flatnonzero(mask)], var_names[mask]
    matrix = matrix.toarray() if sp.issparse(matrix) else np.asarray(matrix)
    return obs_names, var_names, matrix.astype(np.float64)


def read_coordinates(path, key, obs_names):
    """obsm[key] of an object, the first two columns, as float64 rows in the order of obs_names."""
    import numpy as np
    from anndata.io import read_elem

    store = open_store(path)
    try:
        if "obsm" not in store or key not in store["obsm"]:
            raise SystemExit(f"{path}: no obsm['{key}'] with the cells' coordinates: give their key with "
                             "--spatial-key")
        coordinates = np.asarray(read_elem(store["obsm"][key]), dtype=np.float64)
        names = read_index(store, "obs")
    finally:
        if hasattr(store, "close"):
            store.close()
    if coordinates.ndim != 2 or coordinates.shape[1] < 2:
        raise SystemExit(f"{path}: obsm['{key}'] has shape {coordinates.shape}, not two or more columns")
    rows = names.get_indexer(obs_names)
    if (rows < 0).any():
        raise SystemExit(f"{path}: {int((rows < 0).sum())} cells of the matrix are not in it")
    coordinates = coordinates[rows, :2]
    if not np.isfinite(coordinates).all():
        raise SystemExit(f"{path}: obsm['{key}'] has missing or infinite coordinates")
    return coordinates


def read_slices(path, key, obs_names):
    """The slice of each cell, as strings in the order of obs_names; one slice when the column is missing (or none)."""
    import numpy as np
    import pandas as pd
    from anndata.io import read_elem

    if key in (None, "", "none"):
        return np.full(len(obs_names), "all", dtype=object), None
    store = open_store(path)
    try:
        if key not in store["obs"]:
            log.warning("no obs column %s: the dataset is one slice", key)
            return np.full(len(obs_names), "all", dtype=object), None
        values = pd.Series(read_elem(store["obs"][key]), index=read_index(store, "obs"))
    finally:
        if hasattr(store, "close"):
            store.close()
    values = values.reindex(obs_names)
    if values.isna().any():
        raise SystemExit(f"obs column {key}: {int(values.isna().sum())} cells have no slice")
    return values.astype(str).to_numpy(dtype=object), key


def apart(coordinates, slices):
    """The coordinates with each slice moved to its own place along x: translated to start at the origin, then
    offset by twice the largest slice's diagonal per slice, so any cell of another slice is farther from a cell than
    every cell of its own slice."""
    import numpy as np

    moved = coordinates.copy()
    names = list(dict.fromkeys(slices))
    diagonal = max(float(np.ptp(coordinates[slices == s], axis=0).dot(np.ptp(coordinates[slices == s], axis=0)) ** 0.5)
                   for s in names)
    step = 2 * diagonal + 1
    for i, name in enumerate(names):
        rows = slices == name
        moved[rows] = coordinates[rows] - coordinates[rows].min(axis=0) + np.array([i * step, 0.0])
    return moved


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
    parser.add_argument("--adata", required=True, help="the matrix object (.h5ad or .zarr), normally log-normalised")
    parser.add_argument("--matrix-key", default="X", help="element with the matrix: X, layers/<name> or raw/X")
    parser.add_argument("--selected", help="feature mask, var['selected'] (default: every gene)")
    parser.add_argument("--coordinates", required=True, help="the counts object, with the coordinates and slices")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--spatial-key", default="spatial", help="obsm key of the cells' coordinates")
    parser.add_argument("--slice-key", help="obs column of the slice (none: one slice)")
    parser.add_argument("--lambda", dest="lam", type=float, default=0.2,
                        help="the neighbourhood's share, 0 to 1 (0.2: cell types; 0.8: domains)")
    parser.add_argument("--k-geom", type=int, default=15, help="spatial neighbours per cell")
    parser.add_argument("--max-m", type=int, default=1, help="highest order of the gradient filter (0: none)")
    parser.add_argument("--nbr-weight-decay", default="scaled_gaussian",
                        choices=["scaled_gaussian", "reciprocal", "uniform", "ranked"])
    parser.add_argument("--n-comps", type=int, default=20)
    parser.add_argument("--seed", type=int, default=4)
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s",
                        stream=sys.stdout)
    start = time.time()
    if not 0 <= args.lam <= 1:
        raise SystemExit(f"--lambda {args.lam}: the neighbourhood's share is between 0 and 1")

    obs_names, var_names, matrix = read_matrix(args.adata, args.matrix_key, args.selected)
    if matrix.shape[1] == 0:
        raise SystemExit("the run selects no gene")
    coordinates = read_coordinates(args.coordinates, args.spatial_key, obs_names)
    slices, slice_key = read_slices(args.coordinates, args.slice_key, obs_names)
    reach = args.k_geom * (args.max_m + 1)
    counts = {s: int((slices == s).sum()) for s in dict.fromkeys(slices)}
    small = [s for s, n in counts.items() if n <= reach]
    if small:
        raise SystemExit(f"slice {small[0]} has {counts[small[0]]} cells, too few for {reach} neighbours each "
                         f"(--k-geom {args.k_geom}, --max-m {args.max_m})")

    import anndata as ad
    import numpy as np
    import pandas as pd
    from banksy.embed_banksy import generate_banksy_matrix
    from banksy.initialize_banksy import initialize_banksy
    from sklearn.decomposition import PCA

    adata = ad.AnnData(X=matrix, obs=pd.DataFrame(index=obs_names), var=pd.DataFrame(index=var_names))
    adata.obsm["coord_xy"] = apart(coordinates, slices)
    adata.obs["x"], adata.obs["y"] = adata.obsm["coord_xy"][:, 0], adata.obsm["coord_xy"][:, 1]
    log.info("BANKSY of %d genes on %d cells in %d slices: lambda %s, %d neighbours, gradient order %d",
             adata.n_vars, adata.n_obs, len(counts), args.lam, args.k_geom, args.max_m)
    # pybanksy prints its progress, matrices included: kept out of the log
    with contextlib.redirect_stdout(io.StringIO()):
        banksy = initialize_banksy(adata, ("x", "y", "coord_xy"), num_neighbours=args.k_geom,
                                   nbr_weight_decay=args.nbr_weight_decay, max_m=args.max_m, plt_edge_hist=False,
                                   plt_nbr_weights=False, plt_agf_angles=False, plt_theta=False)
        _, combined = generate_banksy_matrix(adata, banksy, [args.lam], args.max_m, verbose=False)
    codes = pd.factorize(pd.Series(slices))[0]
    crossing = 0
    for m, weights in banksy[args.nbr_weight_decay]["weights"].items():
        rows = np.repeat(np.arange(weights.shape[0]), np.diff(weights.indptr))
        crossing += int((codes[weights.indices] != codes[rows]).sum())
    if crossing:
        raise SystemExit(f"{crossing} spatial neighbours cross slices")

    x = np.nan_to_num(np.asarray(combined.X, dtype=np.float64))
    n_comps = min(args.n_comps, min(x.shape) - 1)
    if n_comps < args.n_comps:
        log.warning("%d components asked for, %d possible", args.n_comps, n_comps)
    pca = PCA(n_components=n_comps, random_state=args.seed)
    embedding = pca.fit_transform(x).astype(np.float32)
    ad.AnnData(obs=pd.DataFrame(index=obs_names), obsm={"X_banksy": embedding}).write_h5ad(f"{args.prefix}.banksy.h5ad")

    params = {"matrix_key": args.matrix_key, "spatial_key": args.spatial_key, "slice_key": slice_key,
              "lambda": args.lam, "k_geom": args.k_geom, "max_m": args.max_m,
              "nbr_weight_decay": args.nbr_weight_decay, "n_comps": args.n_comps, "seed": args.seed}
    summary = {
        "step": "banksy",
        "key": "X_banksy",
        "n_obs": int(adata.n_obs),
        "n_features": int(adata.n_vars),
        "n_banksy_features": int(x.shape[1]),
        "n_slices": len(counts),
        "n_dims": int(embedding.shape[1]),
        "cross_slice_neighbours": crossing,
        "finite": bool(np.isfinite(embedding).all()),
        "variance_ratio": round(float(pca.explained_variance_ratio_.sum()), 4),
        "params": params,
        "versions": versions("pybanksy", "scikit-learn", "anndata"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.banksy.json", "w") as handle:
        json.dump(summary, handle, indent=2)


if __name__ == "__main__":
    main()
