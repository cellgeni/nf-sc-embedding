#!/usr/bin/env python3
"""Select highly variable genes with scanpy's highly_variable_genes.

Without --normalized, writes <prefix>.hvg.h5ad as a feature mask: every gene of the input, in its order, with
var['selected'] and the selection statistics, and no cells. With --normalized (the output of scanpy/log1pnorm), writes
the selected genes of that object instead: X float32 CSR, the cell names and the statistics. Also <prefix>.hvg.json,
a summary. CPU only.

Flavours seurat and cell_ranger select on log-normalised values, so they need --normalized; seurat_v3,
seurat_v3_paper and pearson_residuals (scanpy's experimental highly_variable_genes: the genes whose analytic Pearson
residuals vary most, with scanpy's theta 100 and clipping) select on the counts. --batch-key selects within each batch and merges. Counts are read from
--adata's --counts-key (X, layers/<name> or raw/X) and must be whole numbers. Genes without counts are never selected:
they are left out before the selection, as scanpy's recipe_zheng17 does. cell_ranger bins genes by percentiles of their
mean, which fails when more than 10% of them have no counts (pandas: "Bin edges must be unique") and otherwise skews
the lowest bin. --normalized is aligned to --adata by cell and gene name.
"""

import argparse
import importlib.metadata
import json
import logging
import os
import platform
import sys
import time

COUNT_FLAVORS = ("seurat_v3", "seurat_v3_paper", "pearson_residuals")
log = logging.getLogger("hvg")


def open_store(path):
    """Root group of an .h5ad (h5py) or .zarr (zarr) store."""
    if str(path).rstrip("/").endswith(".zarr") or os.path.isdir(path):
        import zarr

        return zarr.open(str(path), mode="r")
    import h5py

    return h5py.File(path, "r")


def axis_names(store, axis):
    from anndata.io import read_elem

    group = store[axis]
    return read_elem(group[group.attrs["_index"]])


def check_counts(matrix, n=1_000_000):
    """Refuse non-integer values: log-normalised data passed as counts would be selected on as counts."""
    import numpy as np

    data = matrix.data[:n]
    if data.size and (np.any(data < 0) or not np.all(np.equal(np.mod(data, 1), 0))):
        raise SystemExit("the counts are not whole numbers: point --counts-key at raw counts")


def read_normalized(path, obs_names, var_names):
    """X of the normalised object, as float32 CSR, with its rows and columns in the order of obs_names and
    var_names."""
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp
    from anndata.io import read_elem

    store = open_store(path)
    try:
        rows = pd.Index(axis_names(store, "obs"))
        cols = pd.Index(axis_names(store, "var"))
        matrix = read_elem(store["X"])
    finally:
        if hasattr(store, "close"):
            store.close()
    matrix = sp.csr_matrix(matrix, dtype=np.float32)
    if not rows.equals(obs_names):
        if set(rows) != set(obs_names):
            raise SystemExit("--normalized holds other cells than --adata")
        matrix = matrix[rows.get_indexer(obs_names)]
    if not cols.equals(var_names):
        if set(cols) != set(var_names):
            raise SystemExit("--normalized holds other genes than --adata: normalise every gene before selecting")
        matrix = matrix[:, cols.get_indexer(var_names)]
    return matrix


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
    parser.add_argument("--adata", required=True, help="dataset object with the counts (.h5ad or .zarr)")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--counts-key", default="X", help="element with the counts: X, layers/<name> or raw/X")
    parser.add_argument("--normalized", help="normalised object (scanpy/log1pnorm): select on it, write its genes")
    parser.add_argument("--flavor", default="seurat", choices=["seurat", "cell_ranger", *COUNT_FLAVORS])
    parser.add_argument("--n-top-genes", type=int, default=5000)
    parser.add_argument("--batch-key", help="obs column: select genes within each batch, then merge")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    start = time.time()
    if args.flavor not in COUNT_FLAVORS and not args.normalized:
        raise SystemExit(f"flavor {args.flavor} selects on log-normalised values: give --normalized")

    import anndata as ad
    import numpy as np
    import pandas as pd
    import scanpy as sc
    import scipy.sparse as sp
    from anndata.io import read_elem

    store = open_store(args.adata)
    try:
        if args.counts_key not in store:
            raise SystemExit(f"no element {args.counts_key} in the input: set the counts key to X, layers/<name> or "
                             "raw/X")
        obs = read_elem(store["obs"])
        var_names = pd.Index(axis_names(store, "var"))
        counts = read_elem(store[args.counts_key])
    finally:
        if hasattr(store, "close"):
            store.close()
    counts = sp.csr_matrix(counts, dtype=np.float32) if sp.issparse(counts) else sp.csr_matrix(
        np.asarray(counts, dtype=np.float32))
    check_counts(counts)
    log.info("%d cells x %d genes, %d non-zeros", counts.shape[0], counts.shape[1], counts.nnz)
    normalized = read_normalized(args.normalized, obs.index, var_names) if args.normalized else None

    expressed = np.bincount(counts.indices[counts.data != 0], minlength=len(var_names)) > 0
    if not expressed.all():
        log.info("%d genes without counts left out before the selection", int((~expressed).sum()))
    columns = np.flatnonzero(expressed)
    adata = ad.AnnData(X=(normalized if normalized is not None else counts)[:, columns],
                       obs=pd.DataFrame(index=obs.index), var=pd.DataFrame(index=var_names[columns]))
    if args.flavor in COUNT_FLAVORS:
        adata.layers["counts"] = counts[:, columns]
    del counts
    if args.batch_key:
        if args.batch_key not in obs:
            raise SystemExit(f"--batch-key {args.batch_key} is not an obs column")
        adata.obs[args.batch_key] = pd.Categorical(obs[args.batch_key].astype(str).to_numpy())
    if args.flavor == "pearson_residuals":
        sc.experimental.pp.highly_variable_genes(adata, flavor="pearson_residuals", n_top_genes=args.n_top_genes,
                                                 batch_key=args.batch_key, layer="counts")
    else:
        sc.pp.highly_variable_genes(adata, flavor=args.flavor, n_top_genes=args.n_top_genes, batch_key=args.batch_key,
                                    layer="counts" if args.flavor in COUNT_FLAVORS else None)

    # Genes left out get no statistics: NaN, or False in a boolean column (an object column of NaN and booleans would
    # not write)
    stats = pd.DataFrame(index=var_names)
    for column, values in adata.var.drop(columns="highly_variable").items():
        stats[column] = values.reindex(var_names, fill_value=False if values.dtype == bool else np.nan)
    selected = adata.var["highly_variable"].reindex(var_names, fill_value=False).to_numpy(dtype=bool)
    if selected.sum() < 2:
        raise SystemExit(f"only {int(selected.sum())} highly variable genes: raise --n-top-genes")
    params = {"counts_key": args.counts_key, "flavor": args.flavor, "n_top_genes": args.n_top_genes,
              "batch_key": args.batch_key, "normalized": bool(args.normalized)}
    if normalized is None:
        out = ad.AnnData(obs=pd.DataFrame(index=pd.Index([], dtype=str)),
                         var=pd.concat([pd.DataFrame({"selected": selected}, index=var_names), stats], axis=1))
    else:
        out = ad.AnnData(X=sp.csr_matrix(normalized[:, np.flatnonzero(selected)], dtype=np.float32),
                         obs=pd.DataFrame(index=obs.index), var=stats.loc[selected])
    out.uns["hvg"] = {k: v for k, v in params.items() if v is not None}
    out.write_h5ad(f"{args.prefix}.hvg.h5ad")

    summary = {
        "step": "hvg",
        "n_obs": int(len(obs.index)),
        "n_vars": int(len(var_names)),
        "n_selected": int(selected.sum()),
        "params": params,
        "device": "cpu",
        "versions": versions("anndata", "scanpy"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.hvg.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    log.info("selected %d of %d genes", selected.sum(), len(var_names))
    return 0


if __name__ == "__main__":
    sys.exit(main())
