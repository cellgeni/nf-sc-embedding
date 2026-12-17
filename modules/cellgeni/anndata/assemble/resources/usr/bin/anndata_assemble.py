#!/usr/bin/env python3
"""One object per dataset with every run's embedding (and UMAP) in obsm, listings of its entries, and each entry as a
file of its own.

By default the output is a copy of the dataset object; with --slim it holds only the dataset's obs (cell names and
annotations) and the obsm entries, so it stays small whatever the size of the count matrix.

Entries: --embeddings and --names are in the same order, as are --keys, --targets, --fields and --groups when given.
An entry is the obsm entry --keys names in its object (by default its first one), written as obsm[<target>]: --targets
gives it, by default X_<name> (a name that starts with X_, such as X_umap_<run>, is used as it is). Only the cell names
and that entry are read, so an object with a count matrix costs no more than a slim one. An obsm entry the dataset
object already has is replaced, with a warning. The key obsp marks a graph entry: its object holds a kNN graph in
obsp['connectivities'] and obsp['distances']. A graph is never put in the object (its target is ignored), and needs
--arrays. Entries are matched to the dataset by cell name: one that holds cells the dataset lacks is refused, and a cell
it lacks is NaN (in a graph, an empty row and column).

Listings: --groups names the listing each entry goes in, <prefix>.<group>.csv and <prefix>.<group>.json (without
--groups, <prefix>.csv and <prefix>.json). Names are unique within a group, targets across groups, and neither names
nor groups contain '/'. The CSV has a row per entry: name, key, its fields, n_dims, n_missing, device, runtime_s (a
graph has no key or n_dims). --fields gives each entry's fields as name=value pairs joined by ';' (or an empty string);
a group's columns are its rows' fields in first-appearance order, and a cell is empty where a row has no value. The
JSON holds n_obs, slim and the entries: each its CSV row's values, plus source (the file read), source_key (the obsm
key read, or obsp) and steps (its step summaries, in order).

Step summaries: --summaries are JSON files. --summary-names gives each one's entry (<group>/<name> with --groups), so an
entry has any number of them, in the order given; without it, there is one per entry, in --names order. device and
runtime_s come from an entry's last summary.

Arrays: with --arrays, <prefix>.arrays/ holds obs_names.txt, the cell names in the output object's order, one per line,
and each entry with its rows (and a graph's columns) in that order: an obsm entry as a .npy file (float32, NaN where a
cell has no value), a graph as <name>.connectivities.npz and <name>.distances.npz (CSR, float32,
scipy.sparse.save_npz). With --groups an entry's files are in <prefix>.arrays/<group>/ and an obsm entry's is
<name>.npy; without, they are in <prefix>.arrays/ and an obsm entry's is <target>.npy.
"""

import argparse
import csv
import json
import logging
import re
import sys
from pathlib import Path

log = logging.getLogger("assemble")

GRAPH = "obsp"
GRAPH_KEYS = ["connectivities", "distances"]
FIXED = ["name", "key", "n_dims", "n_missing", "device", "runtime_s", "source", "source_key", "steps"]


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
    """The cell names and one entry of an .h5ad file or .zarr store: an obsm entry (the first one when key is None),
    or with key obsp its graph, the pair (connectivities, distances)."""
    import anndata as ad

    if Path(path).is_dir():
        import zarr

        return read_names_and_entry(ad, zarr.open(path, mode="r"), path, key)
    import h5py

    with h5py.File(path, "r") as f:
        return read_names_and_entry(ad, f, path, key)


def read_names_and_entry(ad, group, path, key):
    if key == GRAPH:
        found = list(group["obsp"].keys()) if "obsp" in group else []
        for k in GRAPH_KEYS:
            if k not in found:
                raise SystemExit(f"{path} has no obsp['{k}']")
        names = ad.io.read_elem(group["obs"]).index
        return names, key, tuple(ad.io.read_elem(group["obsp"][k]) for k in GRAPH_KEYS)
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


def parse_fields(text, name):
    """An entry's fields, from name=value pairs joined by ';' (none from an empty string)."""
    fields = {}
    for pair in text.split(";") if text else []:
        field, sep, value = pair.partition("=")
        if not sep or not field:
            raise SystemExit(f"{name}: malformed field '{pair}' (fields are name=value pairs joined by ';')")
        if field in FIXED:
            raise SystemExit(f"{name}: field '{field}' is named like a fixed column ({', '.join(FIXED)})")
        if field in fields:
            raise SystemExit(f"{name}: field '{field}' is given twice")
        fields[field] = value
    return fields


def align_graph(matrix, positions, n_obs):
    """A cells × cells matrix on the dataset's cells, float32 CSR: the entry's cell i is the dataset's cell
    positions[i]. A cell the entry lacks gets an empty row and column; stored zeros stay stored."""
    import numpy as np
    import scipy.sparse as sp

    coo = sp.coo_matrix(matrix)
    return sp.csr_matrix((coo.data.astype(np.float32), (positions[coo.row], positions[coo.col])),
                         shape=(n_obs, n_obs))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--adata", required=True, help="dataset object (.h5ad or .zarr)")
    parser.add_argument("--embeddings", required=True, nargs="+", help="objects holding the entries (.h5ad or .zarr)")
    parser.add_argument("--names", required=True, nargs="+", help="entry names, in the order of --embeddings")
    parser.add_argument("--keys", nargs="+", help="obsm key to take from each object (default: its first one), or obsp")
    parser.add_argument("--targets", nargs="+", help="obsm key each entry is written under (default: X_<name>)")
    parser.add_argument("--fields", nargs="+", help="each entry's extra columns, name=value pairs joined by ';'")
    parser.add_argument("--groups", nargs="+", help="the listing each entry goes in")
    parser.add_argument("--summaries", nargs="+", help="step summaries (JSON)")
    parser.add_argument("--summary-names", nargs="+",
                        help="the entry each summary describes, <group>/<name> with --groups (default: one per entry)")
    parser.add_argument("--slim", action="store_true", help="keep only obs and obsm, not the dataset's matrices")
    parser.add_argument("--arrays", action="store_true", help="also write each entry to <prefix>.arrays/")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")

    names = args.names
    n = len(names)
    if len(args.embeddings) != n:
        raise SystemExit(f"{len(args.embeddings)} objects but {n} names")
    for option in ["keys", "targets", "fields", "groups"]:
        values = getattr(args, option)
        if values is not None and len(values) != n:
            raise SystemExit(f"{n} names but {len(values)} {option}")
    keys = args.keys or [None] * n
    groups = args.groups or [None] * n
    is_graph = [k == GRAPH for k in keys]
    if any(is_graph) and not args.arrays:
        raise SystemExit("a graph entry (key obsp) is written only as arrays: it needs --arrays")
    for label in names + (args.groups or []):
        if not label or "/" in label:
            raise SystemExit(f"'{label}': names and groups are not empty and contain no '/'")
    seen = set()
    for group, name in zip(groups, names):
        if (group, name) in seen:
            raise SystemExit(f"name {name} is given twice" + (f" in group {group}" if group else ""))
        seen.add((group, name))
    targets = [None if g else (t or obsm_key(name))
               for g, t, name in zip(is_graph, args.targets or [None] * n, names)]
    shared = sorted({t for t in targets if t is not None and targets.count(t) > 1})
    if shared:
        raise SystemExit(f"target {shared[0]} is given to more than one entry")
    fields = [parse_fields(text, name) for text, name in zip(args.fields or [""] * n, names)]

    steps = [[] for _ in names]
    if args.summary_names is not None:
        if not args.summaries or len(args.summaries) != len(args.summary_names):
            raise SystemExit(f"{len(args.summaries or [])} summaries but {len(args.summary_names)} summary names")
        index = {(g, name): i for i, (g, name) in enumerate(zip(groups, names))}
        for path, label in zip(args.summaries, args.summary_names):
            group, _, name = label.partition("/") if args.groups else (None, "", label)
            if (group, name) not in index:
                raise SystemExit(f"summary {path} is for {label}, which is not an entry"
                                 + (" (<group>/<name> with groups)" if args.groups else ""))
            steps[index[(group, name)]].append(json.loads(Path(path).read_text()))
    elif args.summaries:
        if len(args.summaries) != n:
            raise SystemExit(f"{n} names but {len(args.summaries)} summaries")
        for i, path in enumerate(args.summaries):
            steps[i].append(json.loads(Path(path).read_text()))

    import anndata as ad
    import numpy as np
    import scipy.sparse as sp

    if args.slim:
        adata = ad.AnnData(obs=read_obs(args.adata))
    else:
        adata = ad.read_h5ad(args.adata) if not Path(args.adata).is_dir() else ad.read_zarr(args.adata)
    folder = Path(f"{args.prefix}.arrays")
    if args.arrays:
        for group in dict.fromkeys(groups):
            (folder / group if group else folder).mkdir(parents=True, exist_ok=True)
    entries = []
    for i, (path, name, key, group) in enumerate(zip(args.embeddings, names, keys, groups)):
        cells, source_key, value = read_entry(path, key)
        extra = cells.difference(adata.obs_names)
        if len(extra):
            raise SystemExit(f"{name}: {len(extra)} cells are not in the dataset (e.g. {extra[0]})")
        positions = adata.obs_names.get_indexer(cells)
        entry = {"name": name}
        if is_graph[i]:
            for k, matrix in zip(GRAPH_KEYS, value):
                if matrix.shape != (len(cells), len(cells)):
                    raise SystemExit(f"{name}: obsp['{k}'] of {path} is {matrix.shape}, not cells × cells")
                sp.save_npz((folder / group if group else folder) / f"{name}.{k}.npz",
                            align_graph(matrix, positions, adata.n_obs))
            log.info("graph %s from %s", name, path)
        else:
            value = np.asarray(value, dtype=np.float32)
            values = np.full((adata.n_obs, value.shape[1]), np.nan, dtype=np.float32)
            values[positions] = value
            target = targets[i]
            if target in adata.obsm:
                log.warning("obsm['%s'] is already in the dataset object: replaced by %s", target, path)
            adata.obsm[target] = values
            if args.arrays:
                np.save(folder / group / f"{name}.npy" if group else folder / f"{target}.npy", values)
            entry["key"] = target
            log.info("obsm['%s'] from %s", target, path)
        entry.update(fields[i])
        if not is_graph[i]:
            entry["n_dims"] = int(values.shape[1])
        last = steps[i][-1] if steps[i] else {}
        entry.update(n_missing=int(adata.n_obs - len(cells)), device=last.get("device"),
                     runtime_s=last.get("runtime_s"), source=Path(path).name, source_key=source_key, steps=steps[i])
        entries.append(entry)
    adata.write_h5ad(f"{args.prefix}.h5ad")
    if args.arrays:
        (folder / "obs_names.txt").write_text("".join(f"{c}\n" for c in adata.obs_names))

    for group in dict.fromkeys(groups):
        listed = [(e, f) for e, f, g in zip(entries, fields, groups) if g == group]
        obsm = any("key" in e for e, _ in listed)
        columns = (["name"] + (["key"] if obsm else []) + list(dict.fromkeys(k for _, f in listed for k in f))
                   + (["n_dims"] if obsm else []) + ["n_missing", "device", "runtime_s"])
        stem = f"{args.prefix}.{group}" if group else args.prefix
        Path(f"{stem}.json").write_text(json.dumps(
            {"n_obs": int(adata.n_obs), "slim": args.slim, "entries": [e for e, _ in listed]}, indent=2) + "\n")
        with open(f"{stem}.csv", "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(columns)
            for e, _ in listed:
                writer.writerow(["" if e.get(c) is None else e[c] for c in columns])
    return 0


if __name__ == "__main__":
    sys.exit(main())
