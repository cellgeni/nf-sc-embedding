#!/usr/bin/env python3
"""Summarise a dataset object without loading its matrices: cells, features, stored values, batches, labels and
coordinates.

Writes <prefix>.inspect.json (n_obs, n_vars, the stored values of each matrix, the batch and label columns and their
value counts, n_labels, the distinct labels among the cells with one, and the coordinates' obsm entry), and n_obs.txt,
n_batches.txt, n_labels.txt, nnz.txt, n_spatial_dims.txt and elements.txt for the workflow. nnz is the largest
matrix's number of stored values (every value of a dense one), which steps that load a matrix size their memory by;
n_spatial_dims is the number of columns of obsm[--spatial-key], 0 without it; elements lists the cells-by-features
matrices (X, raw/X, layers/<name>), joined by commas, so that the workflow can refuse a run that reads one the object
does not have. Fails on duplicate cell names, which would make every later
alignment by name ambiguous. A missing batch column counts as one batch; a missing label column is reported, not an
error.
"""

import argparse
import json
import os
import sys


def open_store(path):
    if str(path).rstrip("/").endswith(".zarr") or os.path.isdir(path):
        import zarr

        return zarr.open(str(path), mode="r")
    import h5py

    return h5py.File(path, "r")


def stored_values(store):
    """Stored values of each matrix (X, raw/X, layers/<name>), read from the array shapes alone."""
    found = {}
    names = ["X", "raw/X"] + [f"layers/{name}" for name in (store["layers"].keys() if "layers" in store else [])]
    for name in names:
        if name not in store:
            continue
        element = store[name]
        if hasattr(element, "keys"):  # a sparse matrix group: data, indices, indptr
            if "data" in element:
                found[name] = int(element["data"].shape[0])
        elif len(element.shape) == 2:
            found[name] = int(element.shape[0]) * int(element.shape[1])
    return found


def column_summary(obs, key, limit=1000):
    if not key:
        return {"key": None, "present": False}
    if key not in obs:
        return {"key": key, "present": False}
    counts = obs[key].astype(str).value_counts()
    return {
        "key": key,
        "present": True,
        "n_values": int(len(counts)),
        "counts": {str(k): int(v) for k, v in counts.head(limit).items()},
    }


def spatial_dims(store, key):
    """Columns of obsm[key] (an array, or a data frame's columns), read from its shape alone; 0 without it."""
    if not key or "obsm" not in store or key not in store["obsm"]:
        return 0
    element = store["obsm"][key]
    if hasattr(element, "keys"):  # a data frame
        return len(element.attrs.get("column-order", []))
    return int(element.shape[1]) if len(element.shape) == 2 else 0


def n_labels(obs, key):
    """Distinct labels among the cells with one (a value neither missing nor blank); 0 without the column."""
    if not key or key not in obs:
        return 0
    labels = obs[key]
    has = labels.notna().to_numpy() & (labels.astype(str).str.strip() != "").to_numpy()
    return int(labels[has].astype(str).nunique())


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adata", required=True, help="dataset object (.h5ad or .zarr)")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--batch-key", help="obs column holding the batch")
    parser.add_argument("--label-key", help="obs column holding the cell labels")
    parser.add_argument("--spatial-key", help="obsm key holding the cells' coordinates")
    args = parser.parse_args(argv)

    import pandas as pd
    from anndata.io import read_elem

    store = open_store(args.adata)
    try:
        obs = read_elem(store["obs"])
        var_group = store["var"]
        n_vars = int(var_group[var_group.attrs["_index"]].shape[0])
        nnz = stored_values(store)
        n_spatial_dims = spatial_dims(store, args.spatial_key)
    finally:
        if hasattr(store, "close"):
            store.close()
    if not pd.Index(obs.index).is_unique:
        duplicated = pd.Index(obs.index)[pd.Index(obs.index).duplicated()].unique()[:5].tolist()
        raise SystemExit(
            f"{len(obs.index) - obs.index.nunique()} duplicate cell names (e.g. {duplicated}): "
            "make them unique per sample with --barcode_delimiter"
        )
    batch = column_summary(obs, args.batch_key)
    label = column_summary(obs, args.label_key)
    n_batches = batch["n_values"] if batch["present"] else 1
    summary = {
        "n_obs": int(obs.shape[0]),
        "n_vars": n_vars,
        "nnz": max(nnz.values(), default=0),
        "stored_values": nnz,
        "n_batches": int(n_batches),
        "n_labels": n_labels(obs, args.label_key),
        "batch": batch,
        "label": label,
        "spatial": {"key": args.spatial_key, "n_dims": n_spatial_dims},
        "elements": list(nnz),
        "obs_columns": [str(c) for c in obs.columns],
    }
    with open(f"{args.prefix}.inspect.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    with open("n_obs.txt", "w") as handle:
        handle.write(f"{summary['n_obs']}\n")
    with open("n_batches.txt", "w") as handle:
        handle.write(f"{summary['n_batches']}\n")
    with open("n_labels.txt", "w") as handle:
        handle.write(f"{summary['n_labels']}\n")
    with open("nnz.txt", "w") as handle:
        handle.write(f"{summary['nnz']}\n")
    with open("n_spatial_dims.txt", "w") as handle:
        handle.write(f"{n_spatial_dims}\n")
    with open("elements.txt", "w") as handle:
        handle.write(",".join(nnz) + "\n")
    if args.batch_key and not batch["present"]:
        print(f"Warning: no obs column {args.batch_key}: the dataset counts as one batch", file=sys.stderr)
    if args.label_key and not label["present"]:
        print(f"Warning: no obs column {args.label_key}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
