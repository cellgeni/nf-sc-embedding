#!/usr/bin/env python3
"""Cut two AnnData stores to the cell names they share, both in the first store's cell order.

    anndata_intersect.py --first FIRST --second SECOND --first-out OUT1 --second-out OUT2 --obs-names NAMES \
        --summary JSON

Keeps the names both stores have, in FIRST's order, writes them to NAMES, one per line, and writes each store cut to
those cells in that order: both outputs list the same cells in the same order, which later steps that hash the
ordered names (scib's same-cells check) or share one names list rely on. A .h5ad store is read backed, so only the
shared cells' rows are loaded; a .zarr store is read whole. An .h5ad store that already holds exactly the shared
cells, in that order, is linked rather than copied. Stops when the stores share no cell. The summary gives each
store's cell count, the shared count, and whether SECOND listed the shared cells in another order.

adata-cli's subset (0.18.1) would stream the cut, but it keeps each store's own order; this script is the fallback
until it can follow the names file's order.
"""

import argparse
import json
import os
import sys


def read_backed(path):
    import anndata as ad

    if str(path).rstrip("/").endswith(".zarr") or os.path.isdir(path):
        return ad.read_zarr(path)
    return ad.read_h5ad(path, backed="r")


def write_cut(adata, path, shared, out):
    """Write `adata` cut to the `shared` names, in their order, to `out`; link an .h5ad store that already is."""
    names = adata.obs_names
    if list(names) == shared and not os.path.isdir(path):
        os.symlink(os.path.realpath(path), out)
        return
    cut = adata[names.get_indexer(shared)].to_memory()
    cut.write_h5ad(out)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--first", required=True, help="first store (.h5ad or .zarr), whose cell order is kept")
    parser.add_argument("--second", required=True, help="second store (.h5ad or .zarr)")
    parser.add_argument("--first-out", required=True, help="the first store, cut (.h5ad)")
    parser.add_argument("--second-out", required=True, help="the second store, cut to the same cells (.h5ad)")
    parser.add_argument("--obs-names", required=True, help="the shared cell names, one per line")
    parser.add_argument("--summary", required=True, help="JSON summary")
    args = parser.parse_args(argv)

    first = read_backed(args.first)
    second = read_backed(args.second)
    first_names = list(first.obs_names)
    second_names = list(second.obs_names)
    in_second = set(second_names)
    shared = [name for name in first_names if name in in_second]
    if not shared:
        raise SystemExit(
            f"{args.first} and {args.second} share no cell names "
            f"(e.g. {first_names[0] if first_names else None!r} and "
            f"{second_names[0] if second_names else None!r})"
        )
    in_shared = set(shared)
    reordered = [name for name in second_names if name in in_shared] != shared

    with open(args.obs_names, "w") as handle:
        handle.write("\n".join(shared) + "\n")
    write_cut(first, args.first, shared, args.first_out)
    write_cut(second, args.second, shared, args.second_out)
    summary = {
        "n_first": len(first_names),
        "n_second": len(second_names),
        "n_shared": len(shared),
        "second_reordered": reordered,
    }
    with open(args.summary, "w") as handle:
        json.dump(summary, handle, indent=2)
    print(
        f"{len(shared)} shared cells: {len(first_names)} in {args.first}, {len(second_names)} in {args.second}"
        + (f" (reordered to {args.first}'s order)" if reordered else ""),
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
