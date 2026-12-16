#!/usr/bin/env python3
"""Latent semantic indexing of ATAC counts: TF-IDF with muon's formula, then a truncated SVD.

Writes <prefix>.lsi.h5ad, a slim embedding: the cell names, obsm['X_lsi'] and uns['lsi'] (stdev = singular value /
sqrt(n_cells - 1)). Also <prefix>.lsi.json, a summary. NumPy/SciPy on CPU, CuPy with --gpu.

Features: var['selected'] of --selected (a feature mask from snapatac2/selectfeatures, matched to the input by name)
or every feature. TF = counts / total counts of the cell x --scale-factor, then log1p; IDF = number of cells / total
counts of the peak, then log1p; TF-IDF = TF x IDF. The cell totals are over every feature and the SVD is of the
selected ones, as in Signac (RunTFIDF on every peak, RunSVD on the top ones). Empty cells and peaks stay zero.
Components are ordered by decreasing singular value and signed so that each cell vector's largest entry is positive
(sklearn's svd_flip); cell embeddings are z-scored per component unless --no-scale-embeddings; --drop-first drops the
first component, which mostly tracks sequencing depth (muon keeps it). Counts come from --counts-key (X, layers/<name>
or raw/X).

The SVD is ARPACK's, through SciPy's svds as in muon (cupyx's svds on the GPU), from a start vector seeded by --seed.
ARPACK spends nearly all its time in sparse matrix-vector products, which SciPy computes on one thread: here they use
every CPU thread (numba), with each entry summed in SciPy's order, so the result is the same. 115,503 cells x 2.3M
peaks (1.35e9 non-zeros) took 2 h with SciPy's products and 36 min on 8 threads (about 650 ARPACK iterations).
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
log = logging.getLogger("lsi")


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


def tfidf(counts, scale_factor, cell_totals=None, gpu=False):
    """CSR float32 TF-IDF of a CSR count matrix (scipy, or cupyx with gpu=True), as muon's tfidf.

    cell_totals, each cell's total counts, default to the sums of the matrix's own columns; main passes the totals
    over every feature when the matrix holds the selected ones.

    The stored values are scaled where they are, so a float32 CSR input is changed in place, and an entry stored twice
    would be transformed twice (main sums duplicates first). muon multiplies by diagonal matrices instead, which copies
    the matrix twice; on the GPU that is a cuSPARSE SpGEMM, which failed with CUSPARSE_STATUS_INSUFFICIENT_RESOURCES at
    1.35e9 non-zeros.
    """
    if gpu:
        import cupy as xp
    else:
        import numpy as xp
    counts = counts.tocsr()
    if counts.dtype != xp.float32:
        counts = counts.astype(xp.float32)
    n_cells = counts.shape[0]
    if cell_totals is None:
        cell_totals = counts.sum(axis=1)
    cell_totals = xp.asarray(cell_totals, dtype=xp.float32).ravel()
    peak_totals = xp.asarray(counts.sum(axis=0)).ravel()
    inv_cell = xp.where(cell_totals > 0, 1.0 / xp.maximum(cell_totals, 1), 0).astype(xp.float32)
    idf = xp.log1p(xp.where(peak_totals > 0, n_cells / xp.maximum(peak_totals, 1), 0)).astype(xp.float32)
    scale = xp.float32(scale_factor if scale_factor not in (None, 0) else 1)
    data = counts.data
    if gpu:
        gpu_tfidf_kernel()(counts.indptr, counts.indices, inv_cell, idf, scale, n_cells, data)
    else:
        data *= xp.repeat(inv_cell, xp.diff(counts.indptr))
        if scale != 1:
            data *= scale
        xp.log1p(data, out=data)
        data *= idf[counts.indices]
    if not bool(xp.all(data)):
        counts.eliminate_zeros()  # only when needed: cupyx copies the matrix to do it
    return counts


def gpu_tfidf_kernel():
    """CUDA kernel computing, in place, the TF-IDF of each stored value of a CSR matrix: one thread per value."""
    import cupy

    return cupy.ElementwiseKernel(
        "raw I indptr, raw I indices, raw T inv_cell, raw T idf, T scale, int64 n_rows",
        "T data",
        """
        long long lo = 0, hi = n_rows;  // binary search of the value's row: indptr[lo] <= i < indptr[lo + 1]
        while (hi - lo > 1) {
            long long mid = (lo + hi) / 2;
            if (indptr[mid] <= i) lo = mid; else hi = mid;
        }
        data = log1pf(data * inv_cell[lo] * scale) * idf[indices[i]];
        """,
        "lsi_tfidf",
    )


def parallel_operator(matrix):
    """A float64 LinearOperator of a SciPy CSR matrix whose products with vectors use every CPU thread (numba).

    A.T is kept as a second CSR matrix, so both products split rows over the threads, and each entry is summed in
    the order SciPy uses (csr_matvec, and csc_matvec for A.T): the products, and so svds, give the same numbers.
    """
    import numba
    import numpy as np
    from scipy.sparse.linalg import LinearOperator

    @numba.njit(parallel=True)
    def kernel(indptr, indices, data, x, out):
        for i in numba.prange(out.shape[0]):
            total = 0.0
            for p in range(indptr[i], indptr[i + 1]):
                total += data[p] * x[indices[p]]
            out[i] = total

    def product(csr):
        def apply(x):
            x = np.ascontiguousarray(x, dtype=np.float64).ravel()
            out = np.empty(csr.shape[0], dtype=np.float64)
            kernel(csr.indptr, csr.indices, csr.data, x, out)
            return out

        return apply

    return LinearOperator(matrix.shape, matvec=product(matrix), rmatvec=product(matrix.T.tocsr()), dtype=np.float64)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--adata", required=True, help="dataset object (.h5ad or .zarr)")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--counts-key", default="X", help="element with the peak counts: X, layers/<name> or raw/X")
    parser.add_argument("--selected", help="feature mask from snapatac2/selectfeatures (default: every feature)")
    parser.add_argument("--scale-factor", type=float, default=1e4, help="multiplies TF before the log")
    parser.add_argument("--n-comps", type=int, default=50)
    parser.add_argument("--no-scale-embeddings", action="store_true", help="keep the raw left singular vectors")
    parser.add_argument("--drop-first", action="store_true", help="drop the first component")
    parser.add_argument("--seed", type=int, default=4, help="seed of ARPACK's start vector")
    parser.add_argument("--gpu", action="store_true", help="compute on the GPU")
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
    counts.sum_duplicates()  # tfidf scales stored values, so each entry must be stored once
    if counts.dtype != np.float32:
        counts = counts.astype(np.float32)
    cell_totals = np.asarray(counts.sum(axis=1)).ravel()  # over every feature, before the selection
    if args.selected:
        selection = ad.read_h5ad(args.selected).var["selected"]
        if not selection.index.equals(var_names):
            if set(selection.index) != set(var_names):
                raise SystemExit("the feature mask was made for other features than this object's")
            selection = selection.reindex(var_names)
        mask = selection.to_numpy(dtype=bool)
    else:
        mask = np.ones(len(var_names), dtype=bool)
    if not mask.all():
        counts = counts[:, np.flatnonzero(mask)]
    log.info("%d cells x %d of %d peaks, %d non-zeros", counts.shape[0], counts.shape[1], len(var_names), counts.nnz)

    n_extra = int(args.drop_first)
    n_comps = min(args.n_comps + n_extra, min(counts.shape) - 1)
    if n_comps < 1 + n_extra:
        raise SystemExit(f"cannot compute LSI of a {counts.shape[0]} x {counts.shape[1]} matrix")
    if n_comps < args.n_comps + n_extra:
        log.warning("%d components requested, %d possible", args.n_comps, n_comps - n_extra)

    if args.gpu:
        if counts.nnz > NNZ_LIMIT:
            raise SystemExit(f"{counts.nnz} non-zeros overflow cuSPARSE's int32 indices: run lsi on CPU")
        gpu_init()
        import cupy as xp
        import cupyx.scipy.sparse as cpsp
        from cupyx.scipy.sparse.linalg import svds

        matrix = tfidf(cpsp.csr_matrix(counts), args.scale_factor, cell_totals, gpu=True)
        del counts
        svd_start = time.time()
        xp.random.seed(args.seed)  # cupyx's svds draws its start vector from cupy.random
        u, s, _ = svds(matrix, k=n_comps)
    else:
        import numpy as xp
        from scipy.sparse.linalg import svds

        matrix = tfidf(counts, args.scale_factor, cell_totals)
        del counts
        svd_start = time.time()
        u, s, _ = svds(parallel_operator(matrix), k=n_comps, random_state=args.seed)
    del matrix
    log.info("SVD of %d components: %.1f s", n_comps, time.time() - svd_start)
    order = xp.argsort(s)[::-1]
    u, s = u[:, order], s[order]
    signs = xp.sign(u[xp.argmax(xp.abs(u), axis=0), xp.arange(u.shape[1])])
    signs[signs == 0] = 1
    u = u * signs
    u, s = to_cpu(u), to_cpu(s)
    if args.drop_first:
        u, s = u[:, 1:], s[1:]
    if not args.no_scale_embeddings:
        u = (u - u.mean(axis=0)) / u.std(axis=0)

    slim = ad.AnnData(
        obs=pd.DataFrame(index=obs_names),
        obsm={"X_lsi": np.asarray(u, dtype=np.float32)},
        uns={"lsi": {"stdev": np.asarray(s / np.sqrt(len(obs_names) - 1), dtype=np.float64)}},
    )
    slim.write_h5ad(f"{args.prefix}.lsi.h5ad")
    params = {"counts_key": args.counts_key, "n_features": int(mask.sum()), "scale_factor": args.scale_factor,
              "n_comps": int(u.shape[1]),
              "scale_embeddings": not args.no_scale_embeddings, "drop_first": args.drop_first, "seed": args.seed}
    summary = {
        "step": "lsi",
        "key": "X_lsi",
        "n_obs": int(slim.n_obs),
        "n_dims": int(u.shape[1]),
        "params": params,
        "device": "gpu" if args.gpu else "cpu",
        "versions": versions("anndata", "numpy", "scipy", "numba", "cupy-cuda12x"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.lsi.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
