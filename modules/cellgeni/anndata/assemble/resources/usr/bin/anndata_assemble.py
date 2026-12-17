#!/usr/bin/env python3
"""One object per dataset with every run's embedding (and UMAP) in obsm.

By default the output is a copy of the dataset object; with --slim it holds only the dataset's obs (cell names and
annotations) and the obsm entries, so it stays small whatever the size of the count matrix.

--embeddings and --names are in the same order; each object's obsm entry --keys names (by default its first one) is
written as obsm['X_<name>'] (a name that starts with X_, such as X_umap_<run>, is used as it is). Only the cell names
and that entry are read, so an object with a count matrix costs no more than a slim one. An obsm entry the dataset
object already has under that name is replaced, with a warning. Slim objects are matched to the dataset by cell name:
one that holds cells the dataset lacks is refused, and cells it lacks are NaN.

Next to the object, <prefix>.json lists the entries (name, key, source file and key, dimensions, cells without a
value) with the step summary of each, given in --summaries (same order), and <prefix>.csv has one row per entry:
name, key, step, n_dims, n_missing, device, runtime_s.

With --arrays, <prefix>.arrays/ also holds every entry as <key>.npy (float32, one row per cell in the output object's
order, NaN where a cell has no value) and obs_names.txt, the cell names in that order, one per line.
"""

import argparse
import csv
import json
import logging
import re
import sys
from pathlib import Path

log = logging.getLogger("assemble")

COLUMNS = ["name", "key", "step", "n_dims", "n_missing", "device", "runtime_s"]


def read_obs(path):
    """The obs of an .h5ad file or .zarr store, without reading its matrices."""
    import anndata as ad

    if Path(path).is_dir():
        import zarr

        return ad.io.read_elem(zarr.open(path, mode="r")["obs"])
    import h5py

    with h5py.File(path, "r") as f:
        return ad.io.read_elem(f["obs"])


def read_entry(path, key):
    """The cell names and one obsm entry (the first one when key is None) of an .h5ad file or .zarr store."""
    import anndata as ad

    if Path(path).is_dir():
        import zarr

        store = zarr.open(path, mode="r")
        return read_names_and_entry(ad, store, path, key)
    import h5py

    with h5py.File(path, "r") as f:
        return read_names_and_entry(ad, f, path, key)


def read_names_and_entry(ad, group, path, key):
    keys = list(group["obsm"].keys()) if "obsm" in group else []
    if not keys:
        raise SystemExit(f"{path} has no obsm entry")
    key = key or keys[0]
    if key not in keys:
        raise SystemExit(f"{path} has no obsm['{key}'] (it has {', '.join(keys)})")
    names = ad.io.read_elem(group["obs"]).index
    return names, key, ad.io.read_elem(group["obsm"][key])


def obsm_key(name):
    return name if name.startswith("X_") else f"X_{re.sub(r'[^A-Za-z0-9_.+-]', '_', name)}"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adata", required=True, help="dataset object (.h5ad or .zarr)")
    parser.add_argument("--embeddings", required=True, nargs="+", help="objects holding the entries (.h5ad or .zarr)")
    parser.add_argument("--names", required=True, nargs="+", help="obsm names, in the order of --embeddings")
    parser.add_argument("--keys", nargs="+", help="obsm key to take from each object (default: its first one)")
    parser.add_argument("--summaries", nargs="+", help="step summaries (JSON), in the order of --embeddings")
    parser.add_argument("--slim", action="store_true", help="keep only obs and obsm, not the dataset's matrices")
    parser.add_argument("--arrays", action="store_true", help="also write each entry as <prefix>.arrays/<key>.npy")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    if len(args.embeddings) != len(args.names):
        raise SystemExit(f"{len(args.embeddings)} objects but {len(args.names)} names")
    if args.summaries and len(args.summaries) != len(args.names):
        raise SystemExit(f"{len(args.names)} names but {len(args.summaries)} summaries")
    if args.keys and len(args.keys) != len(args.names):
        raise SystemExit(f"{len(args.names)} names but {len(args.keys)} keys")

    import anndata as ad
    import numpy as np

    if args.slim:
        adata = ad.AnnData(obs=read_obs(args.adata))
    else:
        adata = ad.read_h5ad(args.adata) if not Path(args.adata).is_dir() else ad.read_zarr(args.adata)
    summaries = args.summaries or [None] * len(args.names)
    keys = args.keys or [None] * len(args.names)
    entries = []
    for path, name, key, summary_path in zip(args.embeddings, args.names, keys, summaries):
        names, source_key, entry = read_entry(path, key)
        extra = names.difference(adata.obs_names)
        if len(extra):
            raise SystemExit(f"{name}: {len(extra)} cells are not in the dataset (e.g. {extra[0]})")
        entry = np.asarray(entry, dtype=np.float32)
        values = np.full((adata.n_obs, entry.shape[1]), np.nan, dtype=np.float32)
        values[adata.obs_names.get_indexer(names)] = entry
        target = obsm_key(name)
        if target in adata.obsm:
            log.warning("obsm['%s'] is already in the dataset object: replaced by %s", target, path)
        adata.obsm[target] = values
        summary = json.loads(Path(summary_path).read_text()) if summary_path else None
        entries.append({
            "name": name,
            "key": target,
            "source": Path(path).name,
            "source_key": source_key,
            "n_dims": int(values.shape[1]),
            "n_missing": int(adata.n_obs - len(names)),
            "summary": summary,
        })
        log.info("obsm['%s'] from %s", target, path)
    adata.write_h5ad(f"{args.prefix}.h5ad")
    if args.arrays:
        folder = Path(f"{args.prefix}.arrays")
        folder.mkdir()
        for e in entries:
            np.save(folder / f"{e['key']}.npy", adata.obsm[e["key"]])
        (folder / "obs_names.txt").write_text("".join(f"{n}\n" for n in adata.obs_names))

    Path(f"{args.prefix}.json").write_text(
        json.dumps({"n_obs": int(adata.n_obs), "slim": args.slim, "entries": entries}, indent=2) + "\n"
    )
    with open(f"{args.prefix}.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=COLUMNS)
        writer.writeheader()
        for e in entries:
            s = e["summary"] or {}
            writer.writerow({"name": e["name"], "key": e["key"], "step": s.get("step", ""), "n_dims": e["n_dims"],
                             "n_missing": e["n_missing"], "device": s.get("device", ""),
                             "runtime_s": s.get("runtime_s", "")})
    return 0


if __name__ == "__main__":
    sys.exit(main())
