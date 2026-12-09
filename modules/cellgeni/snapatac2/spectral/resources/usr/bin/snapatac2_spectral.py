#!/usr/bin/env python3
"""Spectral embedding of ATAC counts (Laplacian eigenmaps), as snapATAC2's tl.spectral.

Writes <prefix>.spectral.h5ad, a slim embedding: the cell names, obsm['X_spectral'] and uns['spectral_eigenvalue'],
and <prefix>.spectral.json, a summary. Features: var['selected'] of --selected (a feature mask from
snapatac2/selectfeatures, matched to the input by name) or every feature.

CPU: snapATAC2 spectral (matrix-free cosine similarity of IDF-weighted counts; Nystrom with --sample-size; jaccard
with --distance-metric jaccard). GPU (--gpu): a CuPy port of snapATAC2's matrix-free cosine algorithm (IDF
log(n / df), row L2 normalisation, degree normalisation, eigsh on X~ X~^T - D^-1), cosine without sampling only.
With weighted_by_sd (default) only positive eigenvalues are kept and the vectors are scaled by their square roots, so
the embedding may have fewer than --n-comps columns; one with none left fails.

Cells similar to no other cell (most have no counts in the features) are embedded at the origin, and the summary
counts them (n_isolated). snapATAC2 would give each cell without counts an eigenvalue-1 component of its own, far from
every other cell, and fail (ARPACK error -9999) on a cell whose features no other cell has or that holds only stored
zeros, so the CPU path runs it on the other cells, with the feature weights it computes from every cell.
"""

import argparse
import importlib.metadata
import json
import logging
import os
import platform
import sys
import time

NNZ_LIMIT = 2**31 - 1
log = logging.getLogger("spectral")

ROW_SCALE = r"""
extern "C" __global__ void row_scale(const int n_rows, const int* indptr, float* data, const float* scales) {
    int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row < n_rows) {
        const float s = scales[row];
        for (int j = indptr[row]; j < indptr[row + 1]; ++j) data[j] *= s;
    }
}
"""


def open_store(path):
    if str(path).rstrip("/").endswith(".zarr") or os.path.isdir(path):
        import zarr

        return zarr.open(str(path), mode="r")
    import h5py

    return h5py.File(path, "r")


def gpu_init():
    import cupy
    import rmm
    from rmm.allocators.cupy import rmm_cupy_allocator

    if cupy.cuda.runtime.getDeviceCount() < 1:
        raise SystemExit("--gpu was given but no GPU is visible")
    rmm.reinitialize(managed_memory=True, pool_allocator=False)
    cupy.cuda.set_allocator(rmm_cupy_allocator)


def versions(*packages):
    found = {"python": platform.python_version()}
    for package in packages:
        try:
            found[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            pass
    return found


def spectral_gpu(counts, n_comps, weighted_by_sd=True, random_state=0, eps=1e-8):
    """CuPy port of snapATAC2's cosine spectral embedding (from cellgeni/nf-cluster snapatac2/cupyspectral).

    A cell's degree is the sum of its similarities to the other cells, computed as sum_f x_if (colsum_f - x_if): that
    is exactly 0 for a cell similar to no other cell (most have no counts in the features), where snapATAC2's
    x (x^T 1) - 1 leaves float32 rounding noise that can pass eps. Such a cell is an isolated node, whose row and D^-1
    term are zero, so it adds eigenvalue-0 directions and is embedded at the origin. (Clamping its degree to eps instead
    gave eigenvalues near -1/eps: with 6 such cells in 115,503, float32 Lanczos returned NaN.) The Lanczos vectors are
    float64; the sparse products stay float32.
    """
    import cupy as cp
    import cupyx.scipy.sparse as cpsp
    from cupyx.scipy.sparse.linalg import LinearOperator, eigsh

    kernel = cp.RawKernel(ROW_SCALE, "row_scale")

    def scale_rows(m, scales):
        kernel(((m.shape[0] + 255) // 256,), (256,),
               (cp.int32(m.shape[0]), m.indptr.astype(cp.int32), m.data, cp.asarray(scales, dtype=cp.float32)))

    x = cpsp.csr_matrix(counts.astype("float32"))
    x.sum_duplicates()
    x.eliminate_zeros()
    n_cells, n_features = x.shape
    df = cp.bincount(x.indices, minlength=n_features).astype(cp.float32)
    x.data *= cp.log(cp.float32(n_cells) / cp.maximum(df, 1))[x.indices]
    row_norm = cp.sqrt(cp.maximum(cp.asarray(x.multiply(x).sum(axis=1)).ravel(), 1e-12))
    scale_rows(x, 1.0 / row_norm)
    others = (x.T @ cp.ones(n_cells, dtype=cp.float32))[x.indices]
    others -= x.data
    others *= x.data
    degree = cp.asarray(cpsp.csr_matrix((others, x.indices, x.indptr), shape=x.shape).sum(axis=1)).ravel()
    del others
    connected = degree > eps
    if not bool(connected.all()):
        log.warning("%d cells are similar to no other cell (most have no counts in the features): they are "
                    "embedded at the origin", int((~connected).sum()))
    degree = cp.where(connected, degree, 1.0)
    scale_rows(x, cp.where(connected, 1.0 / cp.sqrt(degree), 0.0))
    inv_degree = cp.where(connected, 1.0 / degree, 0.0).astype(cp.float64)
    xt = x.T.tocsr()

    def matvec(v):
        v = cp.asarray(v, dtype=cp.float64).ravel()
        return (x @ (xt @ v.astype(cp.float32))).astype(cp.float64) - inv_degree * v

    operator = LinearOperator((n_cells, n_cells), matvec=matvec, dtype=cp.float64)
    v0 = cp.random.RandomState(random_state).standard_normal(n_cells)
    evals, evecs = eigsh(operator, k=n_comps, which="LM", v0=v0 / cp.linalg.norm(v0))
    order = cp.argsort(evals)[::-1]
    evals, evecs = evals[order], evecs[:, order]
    evecs[~connected] = 0  # exactly: Lanczos leaves rounding noise in directions of eigenvalue 0
    if weighted_by_sd:
        keep = evals > 0
        evals = evals[keep]
        evecs = evecs[:, keep] * cp.sqrt(evals)
    return evals.get(), evecs.get()


def idf(counts, smooth=False):
    """snapATAC2's feature weights (counts: CSR without explicit zeros): log(n / df), df being the number of cells with
    the feature, as its cosine spectral computes them; with smooth, log(n / (1 + df)), as its idf() does for jaccard."""
    import numpy as np

    df = np.bincount(counts.indices, minlength=counts.shape[1]).astype(np.float64)
    return np.log(counts.shape[0] / (df + 1 if smooth else np.maximum(df, 1)))


def degrees(counts, weights, block_nnz=1 << 26):
    """Each cell's degree in snapATAC2's cosine graph, as spectral_gpu computes it but in float64: the sum of its
    similarities to the other cells, sum_f x_if (colsum_f - x_if), x being the weighted counts with rows scaled to unit
    length. Two passes over blocks of rows holding about block_nnz values, so that memory stays small."""
    import numpy as np

    n_cells = counts.shape[0]
    step = max(1, int(block_nnz * n_cells / max(counts.nnz, 1)))

    def unit_rows(start):
        rows = counts[start:start + step].astype(np.float64)
        rows.data *= weights[rows.indices]
        squares = np.asarray(rows.power(2).sum(axis=1)).ravel()
        rows.data /= np.repeat(np.sqrt(np.maximum(squares, 1e-12)), np.diff(rows.indptr))
        return rows

    colsum = np.zeros(counts.shape[1])
    for start in range(0, n_cells, step):
        colsum += np.asarray(unit_rows(start).sum(axis=0)).ravel()
    degree = np.empty(n_cells)
    for start in range(0, n_cells, step):
        rows = unit_rows(start)
        rows.data *= colsum[rows.indices] - rows.data
        degree[start:start + step] = np.asarray(rows.sum(axis=1)).ravel()
    return degree


def spectral_cpu(counts, n_comps, weighted_by_sd=True, random_state=0, sample_size=None, distance_metric="cosine",
                 threads=1, eps=1e-8):
    """snapATAC2's spectral embedding (counts: CSR without explicit zeros), with the cells similar to no other cell
    (degree <= eps, as spectral_gpu decides) at the origin.

    snapATAC2 is run on the other cells, with the feature weights it computes from every cell: the embedding is the one
    it gives them in the whole matrix, without the components of the cells left out (which share eigenvalue 1 with the
    trivial component, so they come out mixed with it). Nystrom with the cosine metric ignores feature weights, so
    there they come from the cells it is given.
    """
    import anndata as ad
    import numpy as np
    import snapatac2 as snap

    connected = degrees(counts, idf(counts)) > eps
    weights = None
    if not connected.all():
        if not connected.any():
            raise SystemExit("no cell shares a feature with another cell: the spectral embedding is empty")
        log.warning("%d cells are similar to no other cell (most have no counts in the features): they are embedded "
                    "at the origin", int((~connected).sum()))
        weights = idf(counts, smooth=distance_metric != "cosine")  # an array: jaccard refuses a list
        counts = counts[connected]
    evals, evecs = snap.tl.spectral(
        ad.AnnData(X=counts.astype(np.float64)), n_comps=n_comps, features=None, random_state=random_state,
        sample_size=sample_size, distance_metric=distance_metric, weighted_by_sd=weighted_by_sd,
        feature_weights=weights, inplace=False, num_threads=threads,
    )
    # The Nystrom path orthogonalises in complex arithmetic; the imaginary parts are zero
    evals, evecs = np.real(evals), np.real(evecs)
    if weights is None:
        return evals, evecs
    embedding = np.zeros((connected.size, evecs.shape[1]), dtype=evecs.dtype)
    embedding[connected] = evecs
    return evals, embedding


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--adata", required=True, help="dataset object (.h5ad or .zarr)")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--selected", help="feature mask from snapatac2/selectfeatures (default: every feature)")
    parser.add_argument("--counts-key", default="X", help="element with the counts: X, layers/<name> or raw/X")
    parser.add_argument("--n-comps", type=int, default=30)
    parser.add_argument("--distance-metric", default="cosine", choices=["cosine", "jaccard"])
    parser.add_argument("--no-weighted-by-sd", action="store_true", help="keep every eigenvector, unscaled")
    parser.add_argument("--sample-size", type=float, help="Nystrom landmark cells: a count, or a fraction <= 1")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--gpu", action="store_true", help="compute on the GPU")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    start = time.time()
    if args.gpu and (args.distance_metric != "cosine" or args.sample_size):
        raise SystemExit("the GPU path computes the full cosine embedding only: drop --sample-size and jaccard")

    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp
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
    counts = sp.csr_matrix(counts) if not sp.issparse(counts) or counts.format != "csr" else counts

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
    counts = counts[:, np.flatnonzero(mask)]
    # snapATAC2 counts any stored value as a cell with the feature, and a row of stored zeros has no length to scale to
    counts.sum_duplicates()
    counts.eliminate_zeros()
    if args.gpu:
        if counts.nnz > NNZ_LIMIT:
            raise SystemExit(f"{counts.nnz} non-zeros overflow cuSPARSE's int32 indices: run spectral on CPU")
        gpu_init()
        evals, evecs = spectral_gpu(counts, n_comps, weighted, args.seed)
    else:
        sample_size = None if args.sample_size is None else (
            args.sample_size if args.sample_size <= 1 else int(args.sample_size))
        evals, evecs = spectral_cpu(counts, n_comps, weighted, args.seed, sample_size, args.distance_metric,
                                    args.threads)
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
    params = {"counts_key": args.counts_key, "n_features": int(mask.sum()), "n_comps": n_comps,
              "distance_metric": args.distance_metric, "weighted_by_sd": weighted, "sample_size": args.sample_size,
              "seed": args.seed}
    summary = {
        "step": "spectral",
        "key": "X_spectral",
        "n_obs": int(slim.n_obs),
        "n_dims": int(evecs.shape[1]),
        "n_isolated": int((~np.asarray(evecs).any(axis=1)).sum()),
        "params": params,
        "device": "gpu" if args.gpu else "cpu",
        "versions": versions("anndata", "snapatac2", "cupy-cuda12x"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.spectral.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
