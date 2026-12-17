#!/usr/bin/env python3
"""One object per dataset with every run's embedding (and UMAP) in obsm.

By default the output is a copy of the dataset object; with --slim it holds only the dataset's obs (cell names and
annotations) and the obsm entries, so it stays small whatever the size of the count matrix.

--embeddings and --names are in the same order; each slim object's first obsm entry is written as
obsm['X_<name>'] (a name that starts with X_, such as X_umap_<run>, is used as it is). An obsm entry the dataset
object already has under that name is replaced, with a warning. Slim objects are matched to the dataset by cell name:
one that holds cells the dataset lacks is refused, and cells it lacks are NaN.

Next to the object, <prefix>.json lists the entries (name, key, source file and key, dimensions, cells without a
value) with the step summary of each, given in --summaries (same order), and <prefix>.csv has one row per entry:
name, key, step, n_dims, n_missing, device, runtime_s.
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


def obsm_key(name):
    return name if name.startswith("X_") else f"X_{re.sub(r'[^A-Za-z0-9_.+-]', '_', name)}"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adata", required=True, help="dataset object (.h5ad or .zarr)")
    parser.add_argument("--embeddings", required=True, nargs="+", help="slim objects")
    parser.add_argument("--names", required=True, nargs="+", help="obsm names, in the order of --embeddings")
    parser.add_argument("--summaries", nargs="+", help="step summaries (JSON), in the order of --embeddings")
    parser.add_argument("--slim", action="store_true", help="keep only obs and obsm, not the dataset's matrices")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    if len(args.embeddings) != len(args.names):
        raise SystemExit(f"{len(args.embeddings)} objects but {len(args.names)} names")
    if args.summaries and len(args.summaries) != len(args.names):
        raise SystemExit(f"{len(args.names)} names but {len(args.summaries)} summaries")

    import anndata as ad
    import numpy as np

    if args.slim:
        adata = ad.AnnData(obs=read_obs(args.adata))
    else:
        adata = ad.read_h5ad(args.adata) if not Path(args.adata).is_dir() else ad.read_zarr(args.adata)
    summaries = args.summaries or [None] * len(args.names)
    entries = []
    for path, name, summary_path in zip(args.embeddings, args.names, summaries):
        slim = ad.read_h5ad(path)
        source_key = next(iter(slim.obsm.keys()))
        extra = slim.obs_names.difference(adata.obs_names)
        if len(extra):
            raise SystemExit(f"{name}: {len(extra)} cells are not in the dataset (e.g. {extra[0]})")
        values = np.full((adata.n_obs, slim.obsm[source_key].shape[1]), np.nan, dtype=np.float32)
        values[adata.obs_names.get_indexer(slim.obs_names)] = np.asarray(slim.obsm[source_key], dtype=np.float32)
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
            "n_missing": int(adata.n_obs - slim.n_obs),
            "summary": summary,
        })
        log.info("obsm['%s'] from %s", target, path)
    adata.write_h5ad(f"{args.prefix}.h5ad")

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
