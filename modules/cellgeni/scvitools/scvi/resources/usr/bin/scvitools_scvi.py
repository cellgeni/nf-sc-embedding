#!/usr/bin/env python3
"""scVI (Lopez et al. 2018): a variational autoencoder of RNA counts, trained with scvi-tools, whose latent means are
an embedding; given a batch column, its decoder models the batch, so the latent space need not encode it.

Reads the counts (--counts-key of --adata: X, layers/<name> or raw/X) in the run's genes: those of the matrix the
step before it wrote (--features, a .h5ad whose var_names are kept), or of its gene mask (--selected,
var['selected']), or every gene. The counts must be non-negative integers. --batch-key, and the obs columns of
--categorical-covariate-keys and --continuous-covariate-keys (joined by commas), come from --adata's obs; a cell
without a value in one of them is an error. A missing batch column counts as one batch, as in the rest of the
pipeline (a single sample has no sample column); a missing covariate column is an error.

--device gpu trains on the GPU and fails when PyTorch sees none; cpu trains on the CPU, with $OMP_NUM_THREADS
threads. scvi-tools' seed is --seed, so a run repeats on the same hardware and software; DataLoader workers are 0.
Without --max-epochs, scvi-tools' heuristic: 400 epochs up to 20,000 cells, then fewer (20,000 / cells x 400).

Writes <prefix>.scvi.h5ad, a slim embedding: the cell names and obsm['X_scvi'] (float32, the latent means);
<prefix>.scvi.model/, the trained model (model.pt, as scvi-tools saves it, without the data) and history.csv (the
training curves per epoch); and <prefix>.scvi.json, a summary.
"""

import argparse
import importlib.metadata
import json
import logging
import os
import platform
import sys
import time

log = logging.getLogger("scvi")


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


def read_names(path, axis):
    """obs_names or var_names of an object, without reading its matrix."""
    store = open_store(path)
    try:
        return read_index(store, axis)
    finally:
        if hasattr(store, "close"):
            store.close()


def batch_column(path, key):
    """The batch column, or None: none asked for ('none' or empty), or missing from the obs, which counts as one batch
    (as for the rest of the pipeline: --batch_key defaults to sample, which only pooling adds)."""
    if key in (None, "", "none"):
        return None
    store = open_store(path)
    try:
        present = key in store["obs"]
    finally:
        if hasattr(store, "close"):
            store.close()
    if not present:
        log.warning("no obs column %s: the dataset counts as one batch", key)
        return None
    return key


def read_counts(path, key, features=None, selected=None, columns=()):
    """An AnnData of the counts at key in the run's features (CSR float32), with the obs columns asked for."""
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp
    from anndata.io import read_elem

    store = open_store(path)
    try:
        if key not in store:
            raise SystemExit(f"{path}: no element {key}")
        obs_names = read_index(store, "obs")
        var_names = read_index(store, "raw/var" if key == "raw/X" else "var")
        missing = [c for c in columns if c not in store["obs"]]
        if missing:
            raise SystemExit(f"{path}: no obs column {', '.join(missing)}")
        obs = pd.DataFrame({c: read_elem(store["obs"][c]) for c in columns}, index=obs_names)
        matrix = read_elem(store[key])
    finally:
        if hasattr(store, "close"):
            store.close()
    if obs_names.has_duplicates:
        raise SystemExit(f"{path} has duplicate cell names")
    matrix = sp.csr_matrix(matrix) if not sp.issparse(matrix) or matrix.format != "csr" else matrix
    if features:
        wanted = read_names(features, "var")
        absent = wanted.difference(var_names)
        if len(absent):
            raise SystemExit(f"{path}: {len(absent)} of the run's {len(wanted)} features are not in the counts, "
                             f"e.g. {absent[0]}")
        keep = var_names.get_indexer(wanted)
    elif selected:
        selection = ad.read_h5ad(selected).var["selected"]
        if set(selection.index) != set(var_names):
            raise SystemExit(f"{path}: the feature mask was made for other features than this object's")
        keep = var_names.get_indexer(selection.index[selection.to_numpy(dtype=bool)])
    else:
        keep = np.arange(len(var_names))
    keep = np.sort(keep)
    matrix = matrix[:, keep].astype(np.float32)
    matrix.sum_duplicates()
    matrix.eliminate_zeros()
    if matrix.nnz and (matrix.data.min() < 0 or not np.all(np.mod(matrix.data, 1) == 0)):
        raise SystemExit(f"{path}: {key} does not hold counts (non-negative integers): give the element "
                         "that does with --counts-key")
    return ad.AnnData(X=matrix, obs=obs, var=pd.DataFrame(index=var_names[keep].astype(str)))


def obs_keys(text):
    """Obs column names joined by commas, or none (empty or 'none')."""
    if not text or text == "none":
        return []
    return [k.strip() for k in text.split(",") if k.strip()]


def check_columns(adata, categorical, continuous):
    """Categorical columns become strings; a cell without a value in any of them is an error."""
    import pandas as pd

    for column in categorical:
        values = adata.obs[column]
        if values.isna().any():
            raise SystemExit(f"obs column {column}: {int(values.isna().sum())} cells have no value")
        adata.obs[column] = pd.Categorical(values.astype(str))
    for column in continuous:
        values = pd.to_numeric(adata.obs[column], errors="coerce")
        if values.isna().any():
            raise SystemExit(f"obs column {column}: {int(values.isna().sum())} cells have no number")
        adata.obs[column] = values.astype("float32")


def device_args(device):
    """scvi-tools' accelerator for --device; the GPU is checked to be there, and named."""
    import torch

    if device == "gpu":
        if not torch.cuda.is_available():
            raise SystemExit("asked for the GPU, but PyTorch sees none (CUDA_VISIBLE_DEVICES="
                             f"{os.environ.get('CUDA_VISIBLE_DEVICES', '')})")
        return {"accelerator": "gpu", "devices": 1}, torch.cuda.get_device_name(0)
    torch.set_num_threads(max(1, int(os.environ.get("OMP_NUM_THREADS", "1"))))
    return {"accelerator": "cpu", "devices": 1}, None


def history_table(model):
    import pandas as pd

    frames = [frame for frame in model.history.values() if len(frame)]
    return pd.concat(frames, axis=1) if frames else pd.DataFrame()


def last(table, column):
    if column in table and table[column].notna().any():
        return round(float(table[column].dropna().iloc[-1]), 4)
    return None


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
    parser.add_argument("--adata", required=True, help="the counts object (.h5ad or .zarr)")
    parser.add_argument("--counts-key", default="X", help="element with the counts: X, layers/<name> or raw/X")
    parser.add_argument("--features", help="object whose var_names are the run's genes")
    parser.add_argument("--selected", help="the run's gene mask, var['selected']")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--batch-key", help="obs column of the batch (none: no batch)")
    parser.add_argument("--categorical-covariate-keys", help="obs columns, joined by commas")
    parser.add_argument("--continuous-covariate-keys", help="obs columns, joined by commas")
    parser.add_argument("--n-latent", type=int, default=10)
    parser.add_argument("--n-hidden", type=int, default=128)
    parser.add_argument("--n-layers", type=int, default=1)
    parser.add_argument("--dropout-rate", type=float, default=0.1)
    parser.add_argument("--gene-likelihood", default="zinb", choices=["zinb", "nb", "poisson"])
    parser.add_argument("--max-epochs", type=int, help="default: scvi-tools' heuristic")
    parser.add_argument("--batch-size", type=int, default=128)
    parser.add_argument("--lr", type=float, default=1e-3)
    parser.add_argument("--seed", type=int, default=4)
    parser.add_argument("--device", choices=["cpu", "gpu"], default="cpu")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s",
                        stream=sys.stdout)
    start = time.time()

    batch = batch_column(args.adata, args.batch_key)
    categorical = obs_keys(args.categorical_covariate_keys)
    continuous = obs_keys(args.continuous_covariate_keys)
    adata = read_counts(args.adata, args.counts_key, args.features, args.selected,
                        ([batch] if batch else []) + categorical + continuous)
    check_columns(adata, ([batch] if batch else []) + categorical, continuous)
    if adata.n_vars == 0:
        raise SystemExit("the run selects no gene")
    empty = int((adata.X.getnnz(axis=1) == 0).sum())
    if empty:
        log.warning("%d cells have no counts in the %d genes", empty, adata.n_vars)

    import anndata as ad
    import numpy as np
    import pandas as pd
    import scvi

    trainer, gpu = device_args(args.device)
    scvi.settings.seed = args.seed
    scvi.settings.dl_num_workers = 0
    scvi.model.SCVI.setup_anndata(adata, batch_key=batch, categorical_covariate_keys=categorical or None,
                                  continuous_covariate_keys=continuous or None)
    model = scvi.model.SCVI(adata, n_latent=args.n_latent, n_hidden=args.n_hidden, n_layers=args.n_layers,
                            dropout_rate=args.dropout_rate, gene_likelihood=args.gene_likelihood)
    log.info("scVI of %d genes on %d cells (%s), %s", adata.n_vars, adata.n_obs,
             f"{adata.obs[batch].nunique()} batches in {batch}" if batch else "no batch", args.device)
    model.train(max_epochs=args.max_epochs, batch_size=args.batch_size, plan_kwargs={"lr": args.lr}, **trainer)

    latent = np.asarray(model.get_latent_representation(), dtype=np.float32)
    ad.AnnData(obs=pd.DataFrame(index=adata.obs_names), obsm={"X_scvi": latent}).write_h5ad(f"{args.prefix}.scvi.h5ad")
    folder = f"{args.prefix}.scvi.model"
    model.save(folder, overwrite=True, save_anndata=False)
    history = history_table(model)
    history.to_csv(os.path.join(folder, "history.csv"), index_label="epoch")

    params = {"counts_key": args.counts_key, "batch_key": batch, "categorical_covariate_keys": categorical,
              "continuous_covariate_keys": continuous, "n_latent": args.n_latent, "n_hidden": args.n_hidden,
              "n_layers": args.n_layers, "dropout_rate": args.dropout_rate, "gene_likelihood": args.gene_likelihood,
              "max_epochs": args.max_epochs, "batch_size": args.batch_size, "lr": args.lr, "seed": args.seed}
    summary = {
        "step": "scvi",
        "key": "X_scvi",
        "n_obs": int(adata.n_obs),
        "n_features": int(adata.n_vars),
        "n_batches": int(adata.obs[batch].nunique()) if batch else 1,
        "n_dims": int(latent.shape[1]),
        "n_empty_cells": empty,
        "finite": bool(np.isfinite(latent).all()),
        "epochs": int(len(history)),
        "elbo_train": last(history, "elbo_train"),
        "reconstruction_loss_train": last(history, "reconstruction_loss_train"),
        "params": params,
        "device": args.device,
        "gpu": gpu,
        "versions": versions("scvi-tools", "torch", "anndata"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.scvi.json", "w") as handle:
        json.dump(summary, handle, indent=2)


if __name__ == "__main__":
    main()
