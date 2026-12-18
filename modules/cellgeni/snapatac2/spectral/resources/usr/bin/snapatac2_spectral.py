#!/usr/bin/env python3
"""Spectral embedding (Laplacian eigenmaps) of the full cosine-similarity graph of an ATAC matrix, as snapATAC2's
tl.spectral computes it, without its feature weighting.

Writes <prefix>.spectral.h5ad, a slim embedding: the cell names, obsm['X_spectral'] and uns['spectral_eigenvalue'],
and <prefix>.spectral.json, a summary. The matrix is --matrix-key of --adata (X, layers/<name> or raw/X): normally the
TF-IDF from atac/tfidf, or the counts when a run skips normalisation; it must not hold negative values. Features:
var['selected'] of --selected (a feature mask, matched to the input by name) or every feature.

The graph links every pair of cells by the cosine similarity of their rows; its normalised Laplacian is never formed
(each Lanczos iteration multiplies by X and X^T), so the cost grows with the stored values, not with the number of
cells squared. snapATAC2 weights features by IDF inside the similarity; here every feature weighs 1, and any weighting
belongs to the normalisation step before (an IDF-weighted matrix gives snapATAC2's own embedding). This runs snapATAC2
spectral, on CPU, with feature weights of one; cellgeni/cupy/spectral is the GPU counterpart, a CuPy port of the same
matrix-free algorithm, with the same options and outputs. With weighted_by_sd (default) only positive eigenvalues are
kept and the vectors are scaled by their square roots, so the embedding may have fewer than --n-comps columns; one
with none left fails.

Cells similar to no other cell (most have no values in the features) are embedded at the origin, and the summary
counts them (n_isolated). snapATAC2 would give each such cell an eigenvalue-1 component of its own, far from every
other cell, and fail (ARPACK error -9999) on a cell whose features no other cell has or that holds only stored zeros,
so it runs on the other cells.
"""

import argparse
import importlib.metadata
import json
import logging
import os
import platform
import sys
import time

log = logging.getLogger("spectral")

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


def degrees(matrix, block_nnz=1 << 26):
    """Each cell's degree in the cosine graph, as cellgeni/cupy/spectral computes it but in float64: the sum of its
    similarities to the other cells, sum_f x_if (colsum_f - x_if), x being the matrix with rows scaled to unit length.
    Two passes over blocks of rows holding about block_nnz values, so that memory stays small."""
    import numpy as np

    n_cells = matrix.shape[0]
    step = max(1, int(block_nnz * n_cells / max(matrix.nnz, 1)))

    def unit_rows(start):
        rows = matrix[start:start + step].astype(np.float64)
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


def spectral_cpu(matrix, n_comps, weighted_by_sd=True, random_state=0, threads=1, eps=1e-8):
    """snapATAC2's spectral embedding (matrix: CSR without explicit zeros) with feature weights of one, and the cells
    similar to no other cell (degree <= eps, as cellgeni/cupy/spectral decides) at the origin.

    snapATAC2 is run on the other cells: the embedding is the one it gives them in the whole matrix, without the
    components of the cells left out (which share eigenvalue 1 with the trivial component, so they come out mixed with
    it).
    """
    import anndata as ad
    import numpy as np
    import snapatac2 as snap

    connected = degrees(matrix) > eps
    if not connected.any():
        raise SystemExit("no cell shares a feature with another cell: the spectral embedding is empty")
    if not connected.all():
        log.warning("%d cells are similar to no other cell (most have no values in the features): they are embedded "
                    "at the origin", int((~connected).sum()))
    evals, evecs = snap.tl.spectral(
        ad.AnnData(X=matrix[connected].astype(np.float64)), n_comps=n_comps, features=None,
        random_state=random_state, weighted_by_sd=weighted_by_sd, feature_weights=np.ones(matrix.shape[1]),
        inplace=False, num_threads=threads,
    )
    evals, evecs = np.real(evals), np.real(evecs)
    embedding = np.zeros((connected.size, evecs.shape[1]), dtype=evecs.dtype)
    embedding[connected] = evecs
    return evals, embedding


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--adata", required=True, help="dataset object (.h5ad or .zarr)")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--selected", help="feature mask, var['selected'] (default: every feature)")
    parser.add_argument("--matrix-key", default="X", help="element with the matrix: X, layers/<name> or raw/X")
    parser.add_argument("--n-comps", type=int, default=50)
    parser.add_argument("--no-weighted-by-sd", action="store_true", help="keep every eigenvector, unscaled")
    parser.add_argument("--seed", type=int, default=4)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    start = time.time()

    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp
    from anndata.io import read_elem

    store = open_store(args.adata)
    try:
        if args.matrix_key not in store:
            raise SystemExit(f"no element {args.matrix_key} in the input")
        obs_group, var_group = store["obs"], store["var"]
        obs_names = pd.Index(read_elem(obs_group[obs_group.attrs["_index"]]))
        var_names = pd.Index(read_elem(var_group[var_group.attrs["_index"]]))
        matrix = read_elem(store[args.matrix_key])
    finally:
        if hasattr(store, "close"):
            store.close()
    matrix = sp.csr_matrix(matrix) if not sp.issparse(matrix) or matrix.format != "csr" else matrix

    if args.selected:
        selection = ad.read_h5ad(args.selected).var["selected"]
        if not selection.index.equals(var_names):
            if set(selection.index) != set(var_names):
                raise SystemExit("the feature mask was made for other features than this object's")
            selection = selection.reindex(var_names)
        mask = selection.to_numpy(dtype=bool)
    else:
        mask = np.ones(len(var_names), dtype=bool)
    # As snapATAC2: at most n_vars - 1 and n_obs - 1 components
    n_comps = min(args.n_comps, int(mask.sum()) - 1, len(obs_names) - 1)
    if n_comps < 1:
        raise SystemExit(f"cannot compute a spectral embedding of {len(obs_names)} cells x {int(mask.sum())} features")
    weighted = not args.no_weighted_by_sd
    matrix = matrix[:, np.flatnonzero(mask)]
    # A row of stored zeros has no length to scale to
    matrix.sum_duplicates()
    matrix.eliminate_zeros()
    if matrix.nnz and matrix.data.min() < 0:
        raise SystemExit("the matrix holds negative values: cosine similarities would be negative, which the "
                         "spectral embedding's graph cannot take")
    evals, evecs = spectral_cpu(matrix, n_comps, weighted, args.seed, args.threads)
    if evecs.shape[1] == 0:
        raise SystemExit(f"no positive eigenvalue among the {n_comps} computed: the spectral embedding is empty")
    if evecs.shape[1] < n_comps:
        log.warning("%d of %d components kept (non-positive eigenvalues dropped)", evecs.shape[1], n_comps)

    slim = ad.AnnData(
        obs=pd.DataFrame(index=obs_names),
        obsm={"X_spectral": np.asarray(evecs, dtype=np.float32)},
        uns={"spectral_eigenvalue": np.asarray(evals, dtype=np.float64)},
    )
    slim.write_h5ad(f"{args.prefix}.spectral.h5ad")
    params = {"matrix_key": args.matrix_key, "n_features": int(mask.sum()), "n_comps": n_comps,
              "weighted_by_sd": weighted, "seed": args.seed}
    summary = {
        "step": "spectral",
        "key": "X_spectral",
        "n_obs": int(slim.n_obs),
        "n_dims": int(evecs.shape[1]),
        "n_isolated": int((~np.asarray(evecs).any(axis=1)).sum()),
        "params": params,
        "device": "cpu",
        "versions": versions("anndata", "snapatac2"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.spectral.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
