#!/usr/bin/env python3
"""ResolVI (Ergen and Yosef 2026): a variational model of spatial RNA counts, trained with scvi-tools (scvi.external),
that explains each cell's counts as its own expression, counts wrongly assigned from its spatial neighbours
(segmentation errors) and background, and embeds the cell's own expression; given a batch column, it models the
batch too.

Reads the counts (--counts-key of --adata: X, layers/<name> or raw/X) in the run's genes: those of the matrix the
step before it wrote (--features, a .h5ad whose var_names are kept), or of its gene mask (--selected,
var['selected']), or every gene. The counts must be non-negative integers. The cells' coordinates are
obsm[--spatial-key] (two or more columns; the first two are used); a cell's spatial neighbours are found among the
cells of its slice (the --slice-key column), never across slices, whose coordinate frames are unrelated. A missing
slice column makes the dataset one slice, and a missing batch column one batch, as in the rest of the pipeline (a
single sample has no sample column). Cells without counts in the run's genes, which ResolVI refuses, are left out of
training and placed at the origin.

--device gpu trains on the GPU and fails when PyTorch sees none; cpu trains on the CPU, with $OMP_NUM_THREADS
threads. scvi-tools' seed is --seed, so a run repeats on the same hardware and software; DataLoader workers are 0.

Writes <prefix>.resolvi.h5ad, a slim embedding: the cell names and obsm['X_resolvi'] (float32, the latent means);
<prefix>.resolvi.model/, the trained model (model.pt, as scvi-tools saves it, without the data) and history.csv (the
training curves per epoch); and <prefix>.resolvi.json, a summary.
"""

import argparse
import importlib.metadata
import json
import logging
import os
import platform
import sys
import time

log = logging.getLogger("resolvi")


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
    if not np.isfinite(coordinates[:, :2]).all():
        raise SystemExit(f"{path}: obsm['{key}'] has missing or infinite coordinates")
    return coordinates[names.get_indexer(obs_names), :2]


def slice_column(path, key):
    """The slice column, or None: none asked for ('none' or empty), or missing from the obs, which makes the dataset
    one slice (a single sample has no sample column)."""
    if key in (None, "", "none"):
        return None
    store = open_store(path)
    try:
        present = key in store["obs"]
    finally:
        if hasattr(store, "close"):
            store.close()
    if not present:
        log.warning("no obs column %s: the dataset is one slice", key)
        return None
    return key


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
    parser.add_argument("--spatial-key", default="spatial", help="obsm key of the cells' coordinates")
    parser.add_argument("--slice-key", help="obs column of the slice (none: one slice)")
    parser.add_argument("--batch-key", help="obs column of the batch (none: no batch)")
    parser.add_argument("--n-neighbors", type=int, default=10, help="spatial neighbours per cell")
    parser.add_argument("--n-latent", type=int, default=10)
    parser.add_argument("--n-hidden", type=int, default=32)
    parser.add_argument("--n-hidden-encoder", type=int, default=128)
    parser.add_argument("--n-layers", type=int, default=2)
    parser.add_argument("--dropout-rate", type=float, default=0.05)
    parser.add_argument("--dispersion", default="gene", choices=["gene", "gene-batch"])
    parser.add_argument("--gene-likelihood", default="nb", choices=["nb", "poisson"])
    parser.add_argument("--max-epochs", type=int, default=50)
    parser.add_argument("--batch-size", type=int, default=512)
    parser.add_argument("--lr", type=float, default=3e-3)
    parser.add_argument("--seed", type=int, default=4)
    parser.add_argument("--device", choices=["cpu", "gpu"], default="cpu")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s",
                        stream=sys.stdout)
    start = time.time()

    batch = batch_column(args.adata, args.batch_key)
    slices = slice_column(args.adata, args.slice_key)
    columns = list(dict.fromkeys([c for c in (batch, slices) if c]))
    adata = read_counts(args.adata, args.counts_key, args.features, args.selected, columns)
    check_columns(adata, columns, [])
    if adata.n_vars == 0:
        raise SystemExit("the run selects no gene")
    coordinates = read_coordinates(args.adata, args.spatial_key, adata.obs_names)

    import anndata as ad
    import numpy as np
    import pandas as pd
    import scvi

    # ResolVI finds each cell's neighbours within its slice (slice_key), else within its batch: a constant slice
    # column keeps a dataset without one whole
    adata.obs["_slice"] = adata.obs[slices] if slices else pd.Categorical(["all"] * adata.n_obs)
    adata.obsm["X_spatial"] = coordinates
    counted = np.asarray(adata.X.sum(axis=1)).ravel() > 0
    empty = int((~counted).sum())
    if empty:
        log.warning("%d cells have no counts in the %d genes: they are left out of training and placed at the origin",
                    empty, adata.n_vars)
    train = adata[counted].copy()
    small = train.obs["_slice"].value_counts()
    small = small[small <= args.n_neighbors + 5]
    if len(small):
        raise SystemExit(f"slice {small.index[0]} has {small.iloc[0]} cells with counts, too few for "
                         f"{args.n_neighbors} spatial neighbours each")

    trainer, gpu = device_args(args.device)
    scvi.settings.seed = args.seed
    scvi.settings.dl_num_workers = 0
    scvi.external.RESOLVI.setup_anndata(train, batch_key=batch,
                                        prepare_data_kwargs={"n_neighbors": args.n_neighbors,
                                                             "spatial_rep": "X_spatial", "slice_key": "_slice"})
    model = scvi.external.RESOLVI(train, n_hidden=args.n_hidden, n_hidden_encoder=args.n_hidden_encoder,
                                  n_latent=args.n_latent, n_layers=args.n_layers, dropout_rate=args.dropout_rate,
                                  dispersion=args.dispersion, gene_likelihood=args.gene_likelihood)
    neighbours = np.asarray(train.obsm["index_neighbor"])
    codes = pd.factorize(train.obs["_slice"].astype(str))[0]
    crossing = int((codes[neighbours] != codes[:, None]).sum())
    if crossing:
        raise SystemExit(f"{crossing} spatial neighbours cross slices")
    log.info("ResolVI of %d genes on %d cells in %d slices (%s), %s", train.n_vars, train.n_obs,
             train.obs["_slice"].nunique(),
             f"{train.obs[batch].nunique()} batches in {batch}" if batch else "no batch", args.device)
    # ResolVI trains through scvi-tools' Pyro mixin, which names the trainer's devices `device`
    model.train(max_epochs=args.max_epochs, batch_size=args.batch_size, lr=args.lr,
                accelerator=trainer["accelerator"], device=trainer["devices"])

    latent = np.zeros((adata.n_obs, args.n_latent), dtype=np.float32)
    latent[counted] = np.asarray(model.get_latent_representation(), dtype=np.float32)
    ad.AnnData(obs=pd.DataFrame(index=adata.obs_names), obsm={"X_resolvi": latent}).write_h5ad(
        f"{args.prefix}.resolvi.h5ad")
    folder = f"{args.prefix}.resolvi.model"
    model.save(folder, overwrite=True, save_anndata=False)
    history = history_table(model)
    history.to_csv(os.path.join(folder, "history.csv"), index_label="epoch")

    params = {"counts_key": args.counts_key, "spatial_key": args.spatial_key, "slice_key": slices,
              "batch_key": batch, "n_neighbors": args.n_neighbors, "n_latent": args.n_latent,
              "n_hidden": args.n_hidden, "n_hidden_encoder": args.n_hidden_encoder, "n_layers": args.n_layers,
              "dropout_rate": args.dropout_rate, "dispersion": args.dispersion,
              "gene_likelihood": args.gene_likelihood, "max_epochs": args.max_epochs, "batch_size": args.batch_size,
              "lr": args.lr, "seed": args.seed}
    summary = {
        "step": "resolvi",
        "key": "X_resolvi",
        "n_obs": int(adata.n_obs),
        "n_features": int(adata.n_vars),
        "n_slices": int(adata.obs["_slice"].nunique()),
        "n_batches": int(adata.obs[batch].nunique()) if batch else 1,
        "n_dims": int(latent.shape[1]),
        "n_empty_cells": empty,
        "cross_slice_neighbours": crossing,
        "finite": bool(np.isfinite(latent).all()),
        "epochs": int(len(history)),
        "elbo_train": last(history, "elbo_train"),
        "params": params,
        "device": args.device,
        "gpu": gpu,
        "versions": versions("scvi-tools", "torch", "pyro-ppl", "anndata"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.resolvi.json", "w") as handle:
        json.dump(summary, handle, indent=2)


if __name__ == "__main__":
    main()
