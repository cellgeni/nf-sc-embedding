#!/usr/bin/env python3
"""MOFA+: a factor model of two modalities measured on the same cells (normally the selected, normalised genes of the
RNA and peaks of the ATAC), whose factors are one embedding of both (mofapy2 through muon's tl.mofa, Argelaguet et al.
2020), on CPU.

--gex and --atac are the two matrices (.h5ad or .zarr: X, or the element --gex-key and --atac-key name), each used
with every feature it has, or those of its feature mask (--gex-selected, --atac-selected: var['selected']): the
pipeline gives each the matrix its run's embedding read, and the mask it read it through. The two must hold the same cells, in any order: the output follows --gex's. Both are modelled as Gaussian,
centred and unscaled (MOFA+'s defaults); --n-factors is the number of factors, --seed MOFA+'s seed, and training
stops when the ELBO converges (convergence mode 'fast') or after 1000 iterations. MOFA+ holds both matrices dense,
in float32: cells x (genes + peaks) x 4 bytes.

Writes <prefix>.mofa.h5ad, a slim embedding: the cell names and obsm['X_mofa'] (float32, one column per factor), and
<prefix>.mofa.json, a summary with the variance each factor explains in each modality, in percent.
"""

import argparse
import importlib.metadata
import json
import logging
import os
import platform
import sys
import time

log = logging.getLogger("mofa")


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
    """An AnnData of the matrix at key (float32, CSR if sparse) with its cell and feature names, limited to the
    features of a mask (var['selected'] of the object at selected) when one is given."""
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp
    from anndata.io import read_elem

    store = open_store(path)
    try:
        if key not in store:
            raise SystemExit(f"no element {key} in {path}")
        obs_names = read_index(store, "obs")
        var_names = read_index(store, "raw/var" if key == "raw/X" else "var")
        matrix = read_elem(store[key])
    finally:
        if hasattr(store, "close"):
            store.close()
    matrix = sp.csr_matrix(matrix, dtype=np.float32) if sp.issparse(matrix) else np.asarray(matrix, np.float32)
    if obs_names.has_duplicates:
        raise SystemExit(f"{path} has duplicate cell names")
    if selected:
        selection = ad.read_h5ad(selected).var["selected"]
        if set(selection.index) != set(var_names):
            raise SystemExit(f"{path}: the feature mask was made for other features than this object's")
        columns = np.sort(var_names.get_indexer(selection.index[selection.to_numpy(dtype=bool)]))
        matrix, var_names = matrix[:, columns], var_names[columns]
    return ad.AnnData(X=matrix, obs=pd.DataFrame(index=obs_names), var=pd.DataFrame(index=var_names.astype(str)))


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
    parser.add_argument("--gex", required=True, help="the RNA matrix (.h5ad or .zarr)")
    parser.add_argument("--gex-key", default="X", help="element of --gex with the matrix: X, layers/<name> or raw/X")
    parser.add_argument("--atac", required=True, help="the ATAC matrix (.h5ad or .zarr)")
    parser.add_argument("--atac-key", default="X", help="element of --atac with the matrix")
    parser.add_argument("--gex-selected", help="feature mask of --gex, var['selected'] (default: every feature)")
    parser.add_argument("--atac-selected", help="feature mask of --atac, var['selected'] (default: every feature)")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--n-factors", type=int, default=10, help="number of factors")
    parser.add_argument("--seed", type=int, default=4)
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    start = time.time()

    import anndata as ad
    import numpy as np
    import pandas as pd

    gex = read_matrix(args.gex, args.gex_key, args.gex_selected)
    atac = read_matrix(args.atac, args.atac_key, args.atac_selected)
    names = gex.obs_names
    if atac.n_obs != gex.n_obs or not atac.obs_names.isin(names).all():
        raise SystemExit(f"the two matrices hold different cells ({gex.n_obs} and {atac.n_obs}, "
                         f"{int(atac.obs_names.isin(names).sum())} shared): MOFA+ needs the same cells in both")
    atac = atac[names].copy()
    clash = gex.var_names.intersection(atac.var_names)
    if len(clash):
        gex.var_names = "gex:" + gex.var_names
        atac.var_names = "atac:" + atac.var_names
    log.info("MOFA+ of %d genes and %d peaks on %d cells, %d factors", gex.n_vars, atac.n_vars, len(names),
             args.n_factors)

    import mudata as md
    import muon as mu

    mdata = md.MuData({"gex": gex, "atac": atac})
    model = f"{args.prefix}.mofa.model.hdf5"
    mu.tl.mofa(mdata, use_var=None, likelihoods="gaussian", n_factors=args.n_factors, convergence_mode="fast",
               use_float32=True, gpu_mode=False, seed=args.seed, outfile=model, save_data=False, save_metadata=False, quiet=True,
               verbose=False)
    factors = np.asarray(mdata.obsm["X_mofa"], dtype=np.float32)
    # muon's uns['mofa']['variance']: each view's fraction of variance explained by each factor (one group)
    variance = mdata.uns.get("mofa", {}).get("variance", {})
    explained = {view: [round(float(v), 4) for v in np.asarray(r2).ravel()] for view, r2 in variance.items()}
    if os.path.exists(model):
        os.remove(model)
    ad.AnnData(obs=pd.DataFrame(index=names), obsm={"X_mofa": factors}).write_h5ad(f"{args.prefix}.mofa.h5ad")

    summary = {
        "step": "mofa",
        "key": "X_mofa",
        "n_obs": len(names),
        "n_features": {"gex": int(gex.n_vars), "atac": int(atac.n_vars)},
        "n_dims": int(factors.shape[1]),
        "variance_explained_pct": explained,
        "finite": bool(np.isfinite(factors).all()),
        "params": {"gex_key": args.gex_key, "atac_key": args.atac_key, "n_factors": args.n_factors,
                   "seed": args.seed},
        "device": "cpu",
        "versions": versions("anndata", "mudata", "muon", "mofapy2"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.mofa.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
