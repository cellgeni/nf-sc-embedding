#!/usr/bin/env python3
"""Figures of one dataset's runs on low-dimensional coordinates (a UMAP or a t-SNE), coloured with scanpy's `color`
argument.

Inputs: the dataset object (for obs columns and genes), one slim object per run with the coordinates in
obsm['X_<basis>'] (--coords; --basis umap or tsne) and the runs' names (--names, same order). --color is a
comma-separated list of obs columns and/or genes, given by var name (a gene id) or by var["gene_symbols"]; genes are
plotted as log-normalised expression, computed for just those genes from --counts-key. A key the dataset lacks is
skipped with a warning. Without any colour, one uncoloured figure per run is drawn.

Writes, with more than one run, plots/<basis>/<colour>[.<page>].png: one panel per run, --max-panels per page; and
plots/<basis>/<colour>/<run>.png for every run and colour, a folder per colour (cells without colours). Only the
requested obs columns and genes are read from the dataset object.

When the dataset object has the cells' coordinates (obsm[--spatial-key], two or more columns), it also draws the cells
at their coordinates, once per colour, whatever the runs: plots/spatial/<colour>.png (cells without colours), with a
panel per slice (the --slice-key column; one panel without it), each in its own frame.
"""

import argparse
import logging
import math
import os
import re
import sys

log = logging.getLogger("plotembedding")


def open_store(path):
    if str(path).rstrip("/").endswith(".zarr") or os.path.isdir(path):
        import zarr

        return zarr.open(str(path), mode="r")
    import h5py

    return h5py.File(path, "r")


def safe(name):
    return re.sub(r"[^A-Za-z0-9_.+-]", "_", str(name))


def gene_positions(keys, var_names, symbols):
    """Each key's var position: by var name first, else by gene symbol (the first gene with it)."""
    import numpy as np

    positions = {}
    for key in keys:
        if key in var_names:
            positions[key] = int(var_names.get_loc(key))
        elif symbols is not None:
            hits = np.flatnonzero(np.asarray(symbols == key))
            if len(hits) > 1:
                log.warning("%d genes have the symbol %s: the first, %s, is drawn", len(hits), key, var_names[hits[0]])
            if len(hits):
                positions[key] = int(hits[0])
    return positions


def load_colours(path, keys, counts_key, target_sum):
    """The requested obs columns and genes as one DataFrame indexed by cell name."""
    import numpy as np
    import pandas as pd
    from anndata.io import read_elem

    store = open_store(path)
    try:
        obs = read_elem(store["obs"])
        var_group = store["var"]
        var_names = pd.Index(read_elem(var_group[var_group.attrs["_index"]]))
        symbols = pd.Index(read_elem(var_group["gene_symbols"])).astype(str) if "gene_symbols" in var_group else None
        columns = [k for k in keys if k in obs.columns]
        positions = gene_positions([k for k in keys if k not in obs.columns], var_names, symbols)
        genes = list(positions)
        missing = [k for k in keys if k not in columns and k not in genes]
        frame = obs[columns].copy()
        if genes:
            if counts_key not in store:
                raise SystemExit(f"genes were asked for but there is no {counts_key} to read them from")
            counts = read_elem(store[counts_key]).tocsr()
            totals = np.asarray(counts.sum(axis=1)).ravel()
            scale = np.divide(target_sum, totals, out=np.zeros_like(totals, dtype=float), where=totals > 0)
            for gene in genes:
                column = np.asarray(counts[:, positions[gene]].todense()).ravel()
                frame[gene] = np.log1p(column * scale)
    finally:
        if hasattr(store, "close"):
            store.close()
    for key in missing:
        log.warning("%s is neither an obs column nor a gene of this dataset: skipped", key)
    return frame, [k for k in keys if k not in missing]


def load_coordinates(path, key, slice_key):
    """The cells' coordinates (the first two columns of obsm[key]) and slices, indexed by cell name; None without
    coordinates. A missing slice column makes one slice."""
    import numpy as np
    import pandas as pd
    from anndata.io import read_elem

    if not key:
        return None
    store = open_store(path)
    try:
        if "obsm" not in store or key not in store["obsm"]:
            return None
        coordinates = np.asarray(read_elem(store["obsm"][key]), dtype=np.float64)
        obs_group = store["obs"]
        names = pd.Index(read_elem(obs_group[obs_group.attrs["_index"]]))
        slices = (pd.Series(read_elem(obs_group[slice_key]), index=names).astype(str)
                  if slice_key and slice_key in obs_group else pd.Series("all", index=names))
    finally:
        if hasattr(store, "close"):
            store.close()
    if coordinates.ndim != 2 or coordinates.shape[1] < 2:
        log.warning("obsm['%s'] has shape %s, not coordinates: no spatial figures", key, coordinates.shape)
        return None
    return pd.DataFrame({"x": coordinates[:, 0], "y": coordinates[:, 1], "slice": slices.to_numpy()}, index=names)


def plot_spatial(frame, cells, colours, args):
    """plots/spatial/<colour>.png: the cells at their coordinates, a panel per slice, each slice in its own frame. A
    colour keeps one scale across the slices: a category its colour, a value the range of every slice's cells."""
    import anndata as ad
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
    import scanpy as sc

    os.makedirs("plots/spatial", exist_ok=True)
    slices = list(dict.fromkeys(cells["slice"]))
    view = ad.AnnData(obs=frame.loc[cells.index].copy(), obsm={"X_spatial": cells[["x", "y"]].to_numpy()})
    for key in colours:
        scale = {}
        categories = None
        if key is not None and not pd.api.types.is_numeric_dtype(view.obs[key]):
            view.obs[key] = view.obs[key].astype("category")
            categories = view.obs[key].cat.categories
            sc.pl.embedding(view, basis="spatial", color=key, show=False)  # sets uns['<key>_colors'] on every cell
            plt.close("all")
        elif key is not None:
            values = view.obs[key].to_numpy(dtype=float)
            if np.isfinite(values).any():
                scale = {"vmin": float(np.nanmin(values)), "vmax": float(np.nanmax(values))}
        ncols = min(args.ncols, len(slices))
        nrows = math.ceil(len(slices) / ncols)
        fig, axes = plt.subplots(nrows, ncols, figsize=(5 * ncols, 5 * nrows), squeeze=False)
        for index, name in enumerate(slices):
            last = index == len(slices) - 1
            part = view[np.asarray(cells["slice"] == name)].copy()
            if categories is not None:
                part.obs[key] = part.obs[key].cat.set_categories(categories)
                part.uns[f"{key}_colors"] = list(view.uns[f"{key}_colors"])
            sc.pl.embedding(part, basis="spatial", color=key, ax=axes.flat[index], show=False, size=args.point_size,
                            title=name if len(slices) > 1 else (key or "cells"),
                            legend_loc="right margin" if last else "none", colorbar_loc="right" if last else None,
                            **scale)
            axes.flat[index].set_aspect("equal")
        for ax in list(axes.flat)[len(slices):]:
            ax.axis("off")
        if key and len(slices) > 1:
            fig.suptitle(key)
        fig.savefig(f"plots/spatial/{safe(key or 'cells')}.png", dpi=args.dpi, bbox_inches="tight")
        plt.close(fig)
    return len(slices)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--adata", required=True, help="dataset object (.h5ad or .zarr)")
    parser.add_argument("--coords", required=True, nargs="+", help="slim objects of coordinates, one per run")
    parser.add_argument("--names", required=True, nargs="+", help="run names, in the order of --coords")
    parser.add_argument("--basis", default="umap", choices=["umap", "tsne"],
                        help="the coordinates: obsm['X_<basis>'], drawn in plots/<basis>/")
    parser.add_argument("--color", default="", help="comma-separated obs columns and genes")
    parser.add_argument("--counts-key", default="X", help="counts for gene colours: X, layers/<name> or raw/X")
    parser.add_argument("--target-sum", type=float, default=1e4, help="normalisation total for gene colours")
    parser.add_argument("--dpi", type=int, default=150)
    parser.add_argument("--point-size", type=float, help="marker size (default: scanpy's, from the cell count)")
    parser.add_argument("--ncols", type=int, default=3, help="panels per row in the comparison figures")
    parser.add_argument("--max-panels", type=int, default=12, help="panels per comparison page")
    parser.add_argument("--spatial-key", help="obsm key of the cells' coordinates (none: no spatial figures)")
    parser.add_argument("--slice-key", help="obs column of the slice (missing: one slice)")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    if len(args.coords) != len(args.names):
        raise SystemExit(f"{len(args.coords)} coordinate objects but {len(args.names)} names")

    import matplotlib

    matplotlib.use("Agg")
    import anndata as ad
    import matplotlib.pyplot as plt
    import pandas as pd
    import scanpy as sc

    keys = [k.strip() for k in args.color.split(",") if k.strip()]
    keys = list(dict.fromkeys(keys))
    frame, keys = load_colours(args.adata, keys, args.counts_key, args.target_sum)
    cells = load_coordinates(args.adata, args.spatial_key, args.slice_key)
    base = f"plots/{args.basis}"
    os.makedirs(base, exist_ok=True)
    obsm_key = f"X_{args.basis}"

    runs = []
    for path, name in zip(args.coords, args.names):
        coords = ad.read_h5ad(path)
        if obsm_key not in coords.obsm:
            raise SystemExit(f"{path} (run {name}) has no obsm['{obsm_key}']")
        missing = coords.obs_names.difference(frame.index)
        if len(missing):
            raise SystemExit(f"{len(missing)} cells of run {name} are not in the dataset (e.g. {missing[0]})")
        view = ad.AnnData(obs=frame.loc[coords.obs_names].copy(), obsm={obsm_key: coords.obsm[obsm_key]})
        runs.append((name, view))

    colours = keys or [None]
    for name, view in runs:
        for key in colours:
            fig = sc.pl.embedding(view, basis=args.basis, color=key, show=False, return_fig=True,
                                  size=args.point_size, title=f"{name}" + (f" — {key}" if key else ""))
            folder = f"{base}/{safe(key or 'cells')}"
            os.makedirs(folder, exist_ok=True)
            fig.savefig(f"{folder}/{safe(name)}.png", dpi=args.dpi, bbox_inches="tight")
            plt.close(fig)

    if len(runs) > 1:
        pages = [runs[i:i + args.max_panels] for i in range(0, len(runs), args.max_panels)]
        for key in colours:
            for number, page in enumerate(pages, start=1):
                ncols = min(args.ncols, len(page))
                nrows = math.ceil(len(page) / ncols)
                fig, axes = plt.subplots(nrows, ncols, figsize=(5 * ncols, 4.5 * nrows), squeeze=False)
                for index, (name, view) in enumerate(page):
                    last = index == len(page) - 1
                    sc.pl.embedding(view, basis=args.basis, color=key, ax=axes.flat[index], show=False,
                                    size=args.point_size, title=name,
                                    legend_loc="right margin" if last else "none", colorbar_loc="right" if last else None)
                for ax in list(axes.flat)[len(page):]:
                    ax.axis("off")
                suffix = f".{number}" if len(pages) > 1 else ""
                fig.savefig(f"{base}/{safe(key or 'cells')}{suffix}.png", dpi=args.dpi, bbox_inches="tight")
                plt.close(fig)
    if cells is not None:
        n_slices = plot_spatial(frame, cells, colours, args)
        log.info("spatial figures of %d slices", n_slices)
    log.info("%s of %d runs, colours: %s", args.basis, len(runs), ", ".join(keys) or "none")
    return 0


if __name__ == "__main__":
    sys.exit(main())
