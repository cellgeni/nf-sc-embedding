#!/usr/bin/env python3
"""scANVI (Xu et al. 2021): scVI with cell-type labels, trained with scvi-tools from a trained scVI model, so cells
of the same label meet in its latent space whatever their batch; cells without a label are kept, unlabelled, and
predicted. Its latent means are the embedding.

Reads the scVI model (--model, a folder saved by scvi-tools) and the data it was trained on: the counts (--counts-key
of --adata) in the same genes (--features or --selected, as for scVI), with the obs columns the model was set up
with. --label-key is the obs column of labels; a cell with no value there (missing or empty) is unlabelled. The
model's genes must be the run's, in its order.

--device gpu trains on the GPU and fails when PyTorch sees none; cpu trains on the CPU. Without --max-epochs,
scvi-tools' default for a pretrained model: its heuristic over 3, between 2 and 10 epochs.

Writes <prefix>.scanvi.h5ad, a slim embedding: the cell names and obsm['X_scanvi'] (float32, the latent means);
<prefix>.scanvi.model/, the trained model (model.pt) and history.csv; and <prefix>.scanvi.json, a summary with the
share of labelled cells whose predicted label is theirs.
"""

import argparse
import importlib.metadata
import json
import logging
import os
import platform
import sys
import time

log = logging.getLogger("scanvi")

UNLABELLED = "__unlabelled__"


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
    parser.add_argument("--model", required=True, help="the trained scVI model's folder")
    parser.add_argument("--label-key", required=True, help="obs column of the labels")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--max-epochs", type=int, help="default: scvi-tools' default for a pretrained model")
    parser.add_argument("--seed", type=int, default=4)
    parser.add_argument("--device", choices=["cpu", "gpu"], default="cpu")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s",
                        stream=sys.stdout)
    start = time.time()

    import anndata as ad
    import numpy as np
    import pandas as pd
    import scvi

    setup = scvi.model.SCVI.load_registry(args.model)["setup_args"]
    batch = setup.get("batch_key")
    categorical = list(setup.get("categorical_covariate_keys") or [])
    continuous = list(setup.get("continuous_covariate_keys") or [])
    model_columns = ([batch] if batch else []) + categorical + continuous
    adata = read_counts(args.adata, args.counts_key, args.features, args.selected,
                        list(dict.fromkeys(model_columns + [args.label_key])))
    for column in ([batch] if batch else []) + categorical:
        adata.obs[column] = pd.Categorical(adata.obs[column].astype(str))
    for column in continuous:
        adata.obs[column] = pd.to_numeric(adata.obs[column]).astype("float32")

    labels = adata.obs[args.label_key]
    known = labels.notna() & (labels.astype(str).str.strip() != "")
    if not known.any():
        raise SystemExit(f"no cell has a label in {args.label_key}: scANVI needs labelled cells")
    if (labels[known].astype(str) == UNLABELLED).any():
        raise SystemExit(f"{args.label_key} uses {UNLABELLED}, which marks unlabelled cells here")
    labels_column = "_scanvi_labels"
    adata.obs[labels_column] = pd.Categorical(np.where(known, labels.astype(str), UNLABELLED))
    n_labels = int(labels[known].astype(str).nunique())

    trainer, gpu = device_args(args.device)
    scvi.settings.seed = args.seed
    scvi.settings.dl_num_workers = 0
    pretrained = scvi.model.SCVI.load(args.model, adata=adata, accelerator=trainer["accelerator"])
    model = scvi.model.SCANVI.from_scvi_model(pretrained, unlabeled_category=UNLABELLED, labels_key=labels_column,
                                              adata=adata)
    log.info("scANVI of %d genes on %d cells, %d labelled with %d labels, %s", adata.n_vars, adata.n_obs,
             int(known.sum()), n_labels, args.device)
    model.train(max_epochs=args.max_epochs, **trainer)

    latent = np.asarray(model.get_latent_representation(), dtype=np.float32)
    ad.AnnData(obs=pd.DataFrame(index=adata.obs_names),
               obsm={"X_scanvi": latent}).write_h5ad(f"{args.prefix}.scanvi.h5ad")
    predicted = np.asarray(model.predict(), dtype=str)
    agreement = float((predicted[known.to_numpy()] == labels[known].astype(str).to_numpy()).mean())
    folder = f"{args.prefix}.scanvi.model"
    model.save(folder, overwrite=True, save_anndata=False)
    history = history_table(model)
    history.to_csv(os.path.join(folder, "history.csv"), index_label="epoch")

    params = {"counts_key": args.counts_key, "label_key": args.label_key, "max_epochs": args.max_epochs,
              "seed": args.seed}
    summary = {
        "step": "scanvi",
        "key": "X_scanvi",
        "n_obs": int(adata.n_obs),
        "n_features": int(adata.n_vars),
        "n_labelled": int(known.sum()),
        "n_labels": n_labels,
        "n_dims": int(latent.shape[1]),
        "finite": bool(np.isfinite(latent).all()),
        "epochs": int(len(history)),
        "label_agreement": round(agreement, 4),
        "params": params,
        "device": args.device,
        "gpu": gpu,
        "versions": versions("scvi-tools", "torch", "anndata"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.scanvi.json", "w") as handle:
        json.dump(summary, handle, indent=2)


if __name__ == "__main__":
    main()
