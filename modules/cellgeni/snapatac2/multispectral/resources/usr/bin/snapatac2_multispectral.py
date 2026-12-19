#!/usr/bin/env python3
"""Joint spectral embedding of a multiome dataset's two modalities, snapATAC2's tl.multi_spectral.

Writes <prefix>.multispectral.h5ad, a slim embedding: the cell names (the gex object's, in its order),
obsm['X_multispectral'] and uns['multispectral_eigenvalue'], and <prefix>.multispectral.json, a summary.

Each modality is the counts (--<modality>-key of --<modality>: X, layers/<name> or raw/X) in the features of the run
it comes from: the features of the matrix that run's embedding read (--<modality>-features, a .h5ad whose var_names
are kept), or its feature mask (--<modality>-selected, var['selected']), or every feature. snapATAC2 weights each
modality's features by IDF (log(n / df)) and scales each cell to unit length, so it reads counts, not a normalised
matrix: a TF-IDF matrix would be weighted twice. The two cosine-similarity graphs are added with equal weights and
the normalised graph's leading eigenvectors are the embedding; with weighted_by_sd (default) only positive eigenvalues
are kept and the vectors are scaled by their square roots, so the embedding may have fewer than --n-comps columns.

Both objects must hold the same cells; the atac rows are put in the gex object's order. Cells similar to no other
cell in either modality (most have no values in the features) are embedded at the origin and counted (n_isolated):
snapATAC2 would give each one a component of its own.
"""

import argparse
import importlib.metadata
import json
import logging
import os
import platform
import time

log = logging.getLogger("multispectral")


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


def read_names(path, axis):
    """obs_names or var_names of an object, without reading its matrix."""
    import pandas as pd
    from anndata.io import read_elem

    store = open_store(path)
    try:
        group = store[axis]
        return pd.Index(read_elem(group[group.attrs["_index"]]))
    finally:
        if hasattr(store, "close"):
            store.close()


def read_modality(path, key, features=None, selected=None):
    """The counts of one modality in its run's features: (obs_names, var_names, CSR float64 without stored zeros)."""
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp
    from anndata.io import read_elem

    store = open_store(path)
    try:
        if key not in store:
            raise SystemExit(f"{path}: no element {key}")
        obs_group, var_group = store["obs"], store["var"]
        obs_names = pd.Index(read_elem(obs_group[obs_group.attrs["_index"]]))
        var_names = pd.Index(read_elem(var_group[var_group.attrs["_index"]]))
        matrix = read_elem(store[key])
    finally:
        if hasattr(store, "close"):
            store.close()
    if key == "raw/X":
        var_names = read_names(path, "raw/var")
    matrix = sp.csr_matrix(matrix) if not sp.issparse(matrix) or matrix.format != "csr" else matrix

    if features:
        wanted = read_names(features, "var")
        missing = wanted.difference(var_names)
        if len(missing):
            raise SystemExit(f"{path}: {len(missing)} of the run's {len(wanted)} features are not in the counts, "
                             f"e.g. {missing[0]}")
        columns = var_names.get_indexer(wanted)
    elif selected:
        selection = ad.read_h5ad(selected).var["selected"]
        if set(selection.index) != set(var_names):
            raise SystemExit(f"{path}: the feature mask was made for other features than this object's")
        columns = var_names.get_indexer(selection.index[selection.to_numpy(dtype=bool)])
    else:
        columns = np.arange(len(var_names))
    columns = np.sort(columns)
    matrix = matrix[:, columns].astype(np.float64)
    matrix.sum_duplicates()
    matrix.eliminate_zeros()
    if matrix.nnz and matrix.data.min() < 0:
        raise SystemExit(f"{path}: the counts hold negative values")
    return obs_names, var_names[columns], matrix


def degrees(matrix, block_nnz=1 << 26):
    """Each cell's degree in snapATAC2's cosine graph of one modality: features weighted by IDF, log(n / df), and
    rows scaled to unit length, then sum_f x_if (colsum_f - x_if). Blocks of rows keep memory small."""
    import numpy as np

    n_cells = matrix.shape[0]
    df = np.bincount(matrix.indices, minlength=matrix.shape[1])
    idf = np.log(n_cells / np.maximum(df, 1))
    step = max(1, int(block_nnz * n_cells / max(matrix.nnz, 1)))

    def unit_rows(start):
        rows = matrix[start:start + step].copy()
        rows.data *= idf[rows.indices]
        squares = np.asarray(rows.power(2).sum(axis=1)).ravel()
        rows.data /= np.repeat(np.sqrt(np.maximum(squares, 1e-12)), np.diff(rows.indptr))
        return rows

    colsum = np.zeros(matrix.shape[1])
    for start in range(0, n_cells, step):
        colsum += np.asarray(unit_rows(start).sum(axis=0)).ravel()
    degree = np.empty(n_cells)
    for start in range(0, n_cells, step):
        rows = unit_rows(start)
        rows.data *= colsum[rows.indices] - rows.data
        degree[start:start + step] = np.asarray(rows.sum(axis=1)).ravel()
    return degree


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for modality in ("gex", "atac"):
        parser.add_argument(f"--{modality}", required=True, help=f"{modality} counts object (.h5ad or .zarr)")
        parser.add_argument(f"--{modality}-key", default="X", help="element with the counts: X, layers/<name> or raw/X")
        parser.add_argument(f"--{modality}-features", help="object whose var_names are the run's features")
        parser.add_argument(f"--{modality}-selected", help="the run's feature mask, var['selected']")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--n-comps", type=int, default=30)
    parser.add_argument("--no-weighted-by-sd", action="store_true", help="keep every eigenvector, unscaled")
    parser.add_argument("--seed", type=int, default=4)
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    start = time.time()

    import anndata as ad
    import numpy as np
    import pandas as pd
    import snapatac2 as snap

    gex_obs, gex_var, gex = read_modality(args.gex, args.gex_key, args.gex_features, args.gex_selected)
    atac_obs, atac_var, atac = read_modality(args.atac, args.atac_key, args.atac_features, args.atac_selected)
    if not gex_obs.is_unique or not atac_obs.is_unique:
        raise SystemExit("cell names are not unique")
    if set(gex_obs) != set(atac_obs):
        raise SystemExit(f"the two objects hold different cells ({len(gex_obs)} gex, {len(atac_obs)} atac, "
                         f"{len(gex_obs.intersection(atac_obs))} in both)")
    atac = atac[atac_obs.get_indexer(gex_obs)]

    connected = (degrees(gex) > 1e-8) | (degrees(atac) > 1e-8)
    if not connected.any():
        raise SystemExit("no cell shares a feature with another cell: the spectral embedding is empty")
    if not connected.all():
        log.warning("%d cells are similar to no other cell in either modality: they are embedded at the origin",
                    int((~connected).sum()))
    # As snapATAC2's spectral: at most n_obs - 1 components
    n_comps = min(args.n_comps, int(connected.sum()) - 1)
    if n_comps < 1:
        raise SystemExit(f"cannot compute a spectral embedding of {int(connected.sum())} cells")
    weighted = not args.no_weighted_by_sd
    views = [ad.AnnData(X=gex[connected]), ad.AnnData(X=atac[connected])]
    evals, evecs = snap.tl.multi_spectral(views, n_comps=n_comps, features=None, random_state=args.seed,
                                          weighted_by_sd=weighted)
    evals, evecs = np.real(evals), np.real(evecs)
    if evecs.shape[1] == 0:
        raise SystemExit(f"no positive eigenvalue among the {n_comps} computed: the spectral embedding is empty")
    if evecs.shape[1] < n_comps:
        log.warning("%d of %d components kept (non-positive eigenvalues dropped)", evecs.shape[1], n_comps)
    embedding = np.zeros((connected.size, evecs.shape[1]), dtype=np.float32)
    embedding[connected] = evecs

    slim = ad.AnnData(
        obs=pd.DataFrame(index=gex_obs),
        obsm={"X_multispectral": embedding},
        uns={"multispectral_eigenvalue": np.asarray(evals, dtype=np.float64)},
    )
    slim.write_h5ad(f"{args.prefix}.multispectral.h5ad")
    params = {"gex_key": args.gex_key, "atac_key": args.atac_key, "n_comps": n_comps, "weighted_by_sd": weighted,
              "seed": args.seed}
    summary = {
        "step": "multispectral",
        "key": "X_multispectral",
        "n_obs": int(slim.n_obs),
        "n_features": {"gex": int(len(gex_var)), "atac": int(len(atac_var))},
        "n_dims": int(embedding.shape[1]),
        "n_isolated": int((~connected).sum()),
        "finite": bool(np.isfinite(embedding).all()),
        "params": params,
        "device": "cpu",
        "versions": versions("anndata", "snapatac2"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.multispectral.json", "w") as handle:
        json.dump(summary, handle, indent=2)


if __name__ == "__main__":
    main()
