#!/usr/bin/env python3
"""biVI (Carilli et al. 2024): a variational autoencoder of each gene's unspliced and spliced counts, whose
decoder gives the parameters of a model of transcription, splicing and degradation; its latent means are the
embedding. Built on scvi-tools (pachterlab/CGCCP_2023's BIVI package); given a batch column, its decoder models the
batch, as scVI's does.

Reads the unspliced and spliced counts of --adata (--unspliced-key and --spliced-key: X or layers/<name>, each
several elements joined by commas, which are summed, such as layers/unspliced,layers/ambiguous) in the run's genes:
those of the matrix the step before it wrote (--features, a .h5ad whose var_names are kept), or of its gene mask
(--selected, var['selected']), or every gene. Both must be non-negative integers. biVI reads them side by side,
the unspliced counts of every gene, then the spliced ones. --batch-key comes from --adata's obs; a missing column
counts as one batch, as in the rest of the pipeline, and a cell without a value is an error.

--mode is the model of transcription: bursty (biVI's Bursty: transcription in geometrically distributed bursts),
extrinsic (NBcorr: a constant rate that varies between cells) or constitutive (Poisson: a constant rate).

--device gpu trains on the GPU and fails when PyTorch sees none; cpu trains on the CPU, with $OMP_NUM_THREADS
threads, and hides any GPU from PyTorch (biVI loads its bursty likelihood's network on the GPU when it sees one).
scvi-tools' seed is --seed, so a run repeats on the same hardware and software; DataLoader workers are 0. Without
--max-epochs, scvi-tools' heuristic: 400 epochs up to 20,000 cells, then fewer (20,000 / cells x 400). The weight of
the KL term warms up over the first half of the epochs, and 90% of the cells train the model (scvi-tools'
default).

A training step whose gradients are not all finite is skipped, and counted (skipped_steps in the summary): biVI's
bursty likelihood divides by the square of each unspliced mean, so its gradient overflows float32 when the decoder
gives a mean below about 1e-13. On PBMC10K one such gradient, at epoch 213 of 400, made every weight NaN; skipping
141 of 31,200 steps trained it to the same final loss as flooring the means. The likelihood itself is biVI's.

Writes <prefix>.bivi.h5ad, a slim embedding: the cell names and obsm['X_bivi'] (float32, the latent means);
<prefix>.bivi.model/, the trained model (model.pt, as scvi-tools saves it, without the data) and history.csv (the
training curves per epoch); and <prefix>.bivi.json, a summary.
"""

import argparse
import importlib.metadata
import json
import logging
import os
import platform
import sys
import time

log = logging.getLogger("bivi")

MODES = {"bursty": "Bursty", "extrinsic": "NBcorr", "constitutive": "Poisson"}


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


def elements(text):
    """Element paths joined by commas: X or layers/<name>, each one the cells by genes of the object's var."""
    keys = [k.strip() for k in (text or "").split(",") if k.strip()]
    if not keys:
        raise SystemExit("no element given")
    bad = [k for k in keys if k != "X" and not (k.startswith("layers/") and len(k) > len("layers/"))]
    if bad:
        raise SystemExit(f"{', '.join(bad)}: give X or layers/<name> (several joined by commas are summed)")
    repeated = sorted({k for k in keys if keys.count(k) > 1})
    if repeated:
        raise SystemExit(f"{', '.join(repeated)} given twice: each element is counted once")
    return keys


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


def read_counts(path, groups, features=None, selected=None, columns=()):
    """The cell names, the obs columns asked for, the run's gene names, and for each named group of elements the sum
    of its elements in the run's genes (CSR float32), checked to be counts."""
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp
    from anndata.io import read_elem

    store = open_store(path)
    try:
        missing = sorted({k for keys in groups.values() for k in keys if k not in store})
        if missing:
            raise SystemExit(f"{path}: no element {', '.join(missing)}")
        obs_names = read_index(store, "obs")
        var_names = read_index(store, "var")
        absent = [c for c in columns if c not in store["obs"]]
        if absent:
            raise SystemExit(f"{path}: no obs column {', '.join(absent)}")
        obs = pd.DataFrame({c: read_elem(store["obs"][c]) for c in columns}, index=obs_names)
        if obs_names.has_duplicates:
            raise SystemExit(f"{path} has duplicate cell names")
        if features:
            wanted = read_names(features, "var")
            outside = wanted.difference(var_names)
            if len(outside):
                raise SystemExit(f"{path}: {len(outside)} of the run's {len(wanted)} features are not in the "
                                 f"counts, e.g. {outside[0]}")
            keep = var_names.get_indexer(wanted)
        elif selected:
            selection = ad.read_h5ad(selected).var["selected"]
            if set(selection.index) != set(var_names):
                raise SystemExit(f"{path}: the feature mask was made for other features than this object's")
            keep = var_names.get_indexer(selection.index[selection.to_numpy(dtype=bool)])
        else:
            keep = np.arange(len(var_names))
        keep = np.sort(keep)
        sums = {}
        for name, keys in groups.items():
            total = None
            for key in keys:
                matrix = read_elem(store[key])
                matrix = sp.csr_matrix(matrix) if not sp.issparse(matrix) or matrix.format != "csr" else matrix
                if matrix.shape != (len(obs_names), len(var_names)):
                    raise SystemExit(f"{path}: {key} is {matrix.shape[0]} x {matrix.shape[1]}, not cells x genes "
                                     f"({len(obs_names)} x {len(var_names)})")
                matrix = matrix[:, keep].astype(np.float32)
                if matrix.nnz and (matrix.data.min() < 0 or not np.all(np.mod(matrix.data, 1) == 0)):
                    raise SystemExit(f"{path}: {key} does not hold counts (non-negative integers): give elements "
                                     f"that do with --{name}-key")
                total = matrix if total is None else total + matrix
            total.sum_duplicates()
            total.eliminate_zeros()
            sums[name] = total
    finally:
        if hasattr(store, "close"):
            store.close()
    return obs, var_names[keep].astype(str), sums


def device_args(device):
    """scvi-tools' accelerator for --device; the GPU is checked to be there, and named. On the CPU, PyTorch is kept
    from any GPU before it starts: biVI puts its bursty likelihood's network on one at import when it sees it."""
    if device == "cpu":
        os.environ["CUDA_VISIBLE_DEVICES"] = ""
    import torch

    if device == "gpu":
        if not torch.cuda.is_available():
            raise SystemExit("asked for the GPU, but PyTorch sees none (CUDA_VISIBLE_DEVICES="
                             f"{os.environ.get('CUDA_VISIBLE_DEVICES', '')})")
        return {"accelerator": "gpu", "devices": 1}, torch.cuda.get_device_name(0)
    torch.set_num_threads(max(1, int(os.environ.get("OMP_NUM_THREADS", "1"))))
    return {"accelerator": "cpu", "devices": 1}, None


def skip_nonfinite():
    """A Lightning callback that drops every gradient of a step whose gradients are not all finite, so Adam leaves
    the weights as they are (a parameter without a gradient is not stepped), and counts those steps."""
    import lightning.pytorch as pl
    import torch

    class SkipNonFinite(pl.Callback):
        skipped = 0

        def on_after_backward(self, trainer, module):
            grads = [p.grad for p in module.parameters() if p.grad is not None]
            if grads and not bool(torch.stack([torch.isfinite(g).all() for g in grads]).all()):
                self.skipped += 1
                for p in module.parameters():
                    p.grad = None

    return SkipNonFinite()


def max_epochs_heuristic(n_obs):
    """scvi-tools' default number of epochs (scvi.model._utils.get_max_epochs_heuristic)."""
    return max(1, min(400, round(20000 / n_obs * 400)))


def history_table(model):
    import pandas as pd

    frames = [frame for frame in model.history.values() if len(frame)]
    return pd.concat(frames, axis=1) if frames else pd.DataFrame()


def last(table, column):
    if column in table and table[column].notna().any():
        return round(float(table[column].dropna().iloc[-1]), 4)
    return None


def bivi_version():
    """biVI's package version and the commit it was installed from (it has no release)."""
    distribution = importlib.metadata.distribution("BIVI")
    try:
        commit = json.loads(distribution.read_text("direct_url.json") or "{}")["vcs_info"]["commit_id"][:7]
    except (KeyError, TypeError, ValueError):
        return distribution.version
    return f"{distribution.version}+{commit}"


def versions(*packages):
    found = {"python": platform.python_version(), "biVI": bivi_version()}
    for package in packages:
        try:
            found[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            pass
    return found


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--adata", required=True, help="the counts object (.h5ad or .zarr)")
    parser.add_argument("--spliced-key", default="layers/spliced",
                        help="elements with the spliced counts, joined by commas (summed): X or layers/<name>")
    parser.add_argument("--unspliced-key", default="layers/unspliced",
                        help="elements with the unspliced counts, joined by commas (summed): X or layers/<name>")
    parser.add_argument("--features", help="object whose var_names are the run's genes")
    parser.add_argument("--selected", help="the run's gene mask, var['selected']")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--mode", default="bursty", choices=sorted(MODES), help="model of transcription")
    parser.add_argument("--batch-key", help="obs column of the batch (none: no batch)")
    parser.add_argument("--n-latent", type=int, default=10)
    parser.add_argument("--n-hidden", type=int, default=128)
    parser.add_argument("--n-layers", type=int, default=3)
    parser.add_argument("--dropout-rate", type=float, default=0.1)
    parser.add_argument("--max-epochs", type=int, help="default: scvi-tools' heuristic")
    parser.add_argument("--batch-size", type=int, default=128)
    parser.add_argument("--lr", type=float, default=1e-3)
    parser.add_argument("--seed", type=int, default=4)
    parser.add_argument("--device", choices=["cpu", "gpu"], default="cpu")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s",
                        stream=sys.stdout)
    start = time.time()

    unspliced_keys, spliced_keys = elements(args.unspliced_key), elements(args.spliced_key)
    shared = sorted(set(unspliced_keys) & set(spliced_keys))
    if shared:
        raise SystemExit(f"{', '.join(shared)} is given as both spliced and unspliced counts")
    batch = batch_column(args.adata, args.batch_key)
    obs, genes, counts = read_counts(args.adata, {"unspliced": unspliced_keys, "spliced": spliced_keys},
                                     args.features, args.selected, [batch] if batch else [])
    if len(genes) == 0:
        raise SystemExit("the run selects no gene")
    if batch:
        if obs[batch].isna().any():
            raise SystemExit(f"obs column {batch}: {int(obs[batch].isna().sum())} cells have no value")
        obs[batch] = obs[batch].astype(str).astype("category")

    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    unspliced, spliced = counts["unspliced"], counts["spliced"]
    matrix = sp.hstack([unspliced, spliced], format="csr")
    empty = int((matrix.getnnz(axis=1) == 0).sum())
    if empty:
        log.warning("%d cells have no counts in the %d genes", empty, len(genes))
    total = float(matrix.sum())
    unspliced_fraction = round(float(unspliced.sum()) / total, 4) if total else None
    var = pd.DataFrame({"gene": list(genes) * 2, "molecule": ["unspliced"] * len(genes) + ["spliced"] * len(genes)},
                       index=[f"{g}_unspliced" for g in genes] + [f"{g}_spliced" for g in genes])
    adata = ad.AnnData(X=matrix, obs=obs, var=var)

    trainer, gpu = device_args(args.device)
    import scvi
    from BIVI import biVI

    max_epochs = args.max_epochs or max_epochs_heuristic(adata.n_obs)
    warmup = max(1, max_epochs // 2)
    scvi.settings.seed = args.seed
    scvi.settings.dl_num_workers = 0
    biVI.biVI.setup_anndata(adata, batch_key=batch)
    model = biVI.biVI(adata, mode=MODES[args.mode], n_latent=args.n_latent, n_hidden=args.n_hidden,
                      n_layers=args.n_layers, dropout_rate=args.dropout_rate)
    log.info("biVI (%s) of %d genes' unspliced and spliced counts on %d cells (%s), %d epochs, %s", args.mode,
             len(genes), adata.n_obs, f"{obs[batch].nunique()} batches in {batch}" if batch else "no batch",
             max_epochs, args.device)
    skip = skip_nonfinite()
    model.train(max_epochs=max_epochs, batch_size=args.batch_size, train_size=0.9,
                plan_kwargs={"lr": args.lr, "n_epochs_kl_warmup": warmup}, callbacks=[skip], **trainer)
    if skip.skipped:
        log.warning("skipped %d training steps whose gradients were not all finite", skip.skipped)

    latent = np.asarray(model.get_latent_representation(), dtype=np.float32)
    ad.AnnData(obs=pd.DataFrame(index=adata.obs_names), obsm={"X_bivi": latent}).write_h5ad(f"{args.prefix}.bivi.h5ad")
    folder = f"{args.prefix}.bivi.model"
    model.save(folder, overwrite=True, save_anndata=False)
    history = history_table(model)
    history.to_csv(os.path.join(folder, "history.csv"), index_label="epoch")

    params = {"unspliced_key": unspliced_keys, "spliced_key": spliced_keys, "mode": args.mode,
              "batch_key": batch, "n_latent": args.n_latent, "n_hidden": args.n_hidden, "n_layers": args.n_layers,
              "dropout_rate": args.dropout_rate, "max_epochs": args.max_epochs, "n_epochs_kl_warmup": warmup,
              "batch_size": args.batch_size, "lr": args.lr, "seed": args.seed}
    summary = {
        "step": "bivi",
        "key": "X_bivi",
        "n_obs": int(adata.n_obs),
        "n_features": int(len(genes)),
        "n_batches": int(obs[batch].nunique()) if batch else 1,
        "n_dims": int(latent.shape[1]),
        "n_empty_cells": empty,
        "unspliced_fraction": unspliced_fraction,
        "finite": bool(np.isfinite(latent).all()),
        "epochs": int(len(history)),
        "skipped_steps": skip.skipped,
        "elbo_train": last(history, "elbo_train"),
        "reconstruction_loss_train": last(history, "reconstruction_loss_train"),
        "params": params,
        "device": args.device,
        "gpu": gpu,
        "versions": versions("scvi-tools", "torch", "anndata"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.bivi.json", "w") as handle:
        json.dump(summary, handle, indent=2)


if __name__ == "__main__":
    main()
