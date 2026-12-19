#!/usr/bin/env python3
"""MultiVI (Ashuach et al. 2023): a variational autoencoder of a multiome dataset's RNA counts and ATAC accessibility
on the same cells, trained with scvi-tools; each modality has an encoder, and their latent positions are combined
into one, whose means are the embedding.

Each modality is the counts (--<modality>-key of --<modality>: X, layers/<name> or raw/X) in the features of the run it
comes from: those of the matrix that run's embedding read (--<modality>-features, a .h5ad whose var_names are kept),
or its feature mask (--<modality>-selected, var['selected']), or every feature. The counts must be non-negative
integers; MultiVI binarises the ATAC itself. The two objects must hold the same cells; the output follows --gex's
order. --batch-key comes from --gex's obs; a missing column counts as one batch.

--device gpu trains on the GPU and fails when PyTorch sees none; cpu trains on the CPU. Training stops early when
the validation loss stops improving (scvi-tools' default for MultiVI), or after --max-epochs (500). Without
--n-hidden and --n-latent, MultiVI's defaults: sqrt(peaks) hidden units and sqrt(hidden units)
dimensions.

Writes <prefix>.multivi.h5ad, a slim embedding: the cell names and obsm['X_multivi'] (float32, the latent means);
<prefix>.multivi.model/, the trained model (model.pt) and history.csv; and <prefix>.multivi.json, a summary.
"""

import argparse
import importlib.metadata
import json
import logging
import os
import platform
import sys
import time

log = logging.getLogger("multivi")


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
                         "that does with the modality's key")
    return ad.AnnData(X=matrix, obs=obs, var=pd.DataFrame(index=var_names[keep].astype(str)))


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
    for modality in ("gex", "atac"):
        parser.add_argument(f"--{modality}", required=True, help=f"{modality} counts object (.h5ad or .zarr)")
        parser.add_argument(f"--{modality}-key", default="X", help="element with the counts: X, layers/<name> or raw/X")
        parser.add_argument(f"--{modality}-features", help="object whose var_names are the run's features")
        parser.add_argument(f"--{modality}-selected", help="the run's feature mask, var['selected']")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--batch-key", help="obs column of --gex with the batch (none: no batch)")
    parser.add_argument("--n-hidden", type=int, help="default: sqrt(peaks)")
    parser.add_argument("--n-latent", type=int, help="default: sqrt(n_hidden)")
    parser.add_argument("--max-epochs", type=int, default=500)
    parser.add_argument("--seed", type=int, default=4)
    parser.add_argument("--device", choices=["cpu", "gpu"], default="cpu")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s",
                        stream=sys.stdout)
    start = time.time()

    import anndata as ad
    import mudata as md
    import numpy as np
    import pandas as pd
    import scvi

    batch = batch_column(args.gex, args.batch_key)
    gex = read_counts(args.gex, args.gex_key, args.gex_features, args.gex_selected, [batch] if batch else [])
    atac = read_counts(args.atac, args.atac_key, args.atac_features, args.atac_selected)
    names = gex.obs_names
    if atac.n_obs != gex.n_obs or not atac.obs_names.isin(names).all():
        raise SystemExit(f"the two objects hold different cells ({gex.n_obs} gex, {atac.n_obs} atac, "
                         f"{int(atac.obs_names.isin(names).sum())} in both): MultiVI needs the same cells in both")
    atac = atac[names].copy()
    if batch:
        if gex.obs[batch].isna().any():
            raise SystemExit(f"obs column {batch}: {int(gex.obs[batch].isna().sum())} cells have no value")
        gex.obs[batch] = pd.Categorical(gex.obs[batch].astype(str))
    if gex.n_vars == 0 or atac.n_vars == 0:
        raise SystemExit(f"the runs select {gex.n_vars} genes and {atac.n_vars} peaks: MultiVI needs both")
    clash = gex.var_names.intersection(atac.var_names)
    if len(clash):
        gex.var_names = "gex:" + gex.var_names
        atac.var_names = "atac:" + atac.var_names

    trainer, gpu = device_args(args.device)
    scvi.settings.seed = args.seed
    scvi.settings.dl_num_workers = 0
    mdata = md.MuData({"rna": gex, "atac": atac})
    scvi.model.MULTIVI.setup_mudata(mdata, batch_key=batch,
                                    modalities={"rna_layer": "rna", "atac_layer": "atac", "batch_key": "rna"})
    model = scvi.model.MULTIVI(mdata, n_hidden=args.n_hidden, n_latent=args.n_latent)
    log.info("MultiVI of %d genes and %d peaks on %d cells (%s), %d hidden units, %d dimensions, %s", gex.n_vars,
             atac.n_vars, len(names), f"{gex.obs[batch].nunique()} batches in {batch}" if batch else "no batch",
             model.module.n_hidden, model.module.n_latent, args.device)
    model.train(max_epochs=args.max_epochs, **trainer)

    latent = np.asarray(model.get_latent_representation(), dtype=np.float32)
    ad.AnnData(obs=pd.DataFrame(index=names), obsm={"X_multivi": latent}).write_h5ad(f"{args.prefix}.multivi.h5ad")
    folder = f"{args.prefix}.multivi.model"
    model.save(folder, overwrite=True, save_anndata=False)
    history = history_table(model)
    history.to_csv(os.path.join(folder, "history.csv"), index_label="epoch")

    params = {"gex_key": args.gex_key, "atac_key": args.atac_key, "batch_key": batch,
              "n_hidden": int(model.module.n_hidden), "n_latent": int(model.module.n_latent),
              "max_epochs": args.max_epochs, "seed": args.seed}
    summary = {
        "step": "multivi",
        "key": "X_multivi",
        "n_obs": len(names),
        "n_features": {"gex": int(gex.n_vars), "atac": int(atac.n_vars)},
        "n_batches": int(gex.obs[batch].nunique()) if batch else 1,
        "n_dims": int(latent.shape[1]),
        "finite": bool(np.isfinite(latent).all()),
        "epochs": int(len(history)),
        "elbo_validation": last(history, "elbo_validation"),
        "params": params,
        "device": args.device,
        "gpu": gpu,
        "versions": versions("scvi-tools", "torch", "anndata", "mudata"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.multivi.json", "w") as handle:
        json.dump(summary, handle, indent=2)


if __name__ == "__main__":
    main()
