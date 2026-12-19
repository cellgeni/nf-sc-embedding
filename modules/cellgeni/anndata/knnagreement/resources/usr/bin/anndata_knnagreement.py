#!/usr/bin/env python3
"""Agreement between the kNN graphs of a folder's runs: for each pair of runs, the mean over cells of the fraction of
a cell's neighbours the two graphs share (|A ∩ B| / min(|A|, |B|), each cell's neighbours being the stored entries of
its row of obsp['distances'], itself left out). 1 means the same graph; it needs no labels and no batches, so it
compares the runs of any dataset.

Inputs: the graphs (--graphs, slim objects with obsp['distances'], e.g. scanpy/neighbors' output) and their run names
(--names, in the same order), matched by cell name: every graph must hold the same cells. Writes
<prefix>.knn_agreement.csv (a run column, then one column per run, in name order), <prefix>.knn_agreement.svg (the
table as a heatmap) and <prefix>.knn_agreement.json (a summary).
"""

import argparse
import importlib.metadata
import json
import logging
import os
import platform
import sys
import time

log = logging.getLogger("knn_agreement")


def read_graph(path):
    """Cell names and the boolean adjacency of obsp['distances'] (CSR, the diagonal left out)."""
    import h5py
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp
    from anndata.io import read_elem

    with h5py.File(path, "r") as store:
        obs = store["obs"]
        names = pd.Index(read_elem(obs[obs.attrs["_index"]]))
        if "obsp" not in store or "distances" not in store["obsp"]:
            raise SystemExit(f"{path} has no obsp['distances']")
        graph = sp.csr_matrix(read_elem(store["obsp"]["distances"]))
    graph.setdiag(0)
    graph.eliminate_zeros()
    graph.data = np.ones_like(graph.data, dtype=np.float32)
    return names, graph


def agreement(a, b):
    """Mean over cells of |A ∩ B| / min(|A|, |B|) (cells without neighbours in either graph are left out)."""
    import numpy as np

    shared = np.asarray(a.multiply(b).sum(axis=1)).ravel()
    smaller = np.minimum(a.getnnz(axis=1), b.getnnz(axis=1))
    keep = smaller > 0
    return float(np.mean(shared[keep] / smaller[keep])) if keep.any() else float("nan")


def versions(*packages):
    found = {"python": platform.python_version()}
    for package in packages:
        try:
            found[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            pass
    return found


def heatmap(table, path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    n = len(table)
    size = max(3.5, 0.45 * n + 2)
    fig, ax = plt.subplots(figsize=(size + 1, size))
    image = ax.imshow(table.to_numpy(), vmin=0, vmax=1, cmap="viridis")
    ax.set_xticks(range(n), table.columns, rotation=90)
    ax.set_yticks(range(n), table.index)
    if n <= 20:
        for i in range(n):
            for j in range(n):
                value = table.iat[i, j]
                ax.text(j, i, f"{value:.2f}", ha="center", va="center", fontsize=7,
                        color="black" if value > 0.6 else "white")
    fig.colorbar(image, ax=ax, fraction=0.046, pad=0.04, label="shared neighbours")
    ax.set_title("kNN agreement between runs")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--graphs", nargs="+", required=True, help="slim objects with obsp['distances']")
    parser.add_argument("--names", nargs="+", required=True, help="run names, in --graphs' order")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    start = time.time()
    if len(args.graphs) != len(args.names):
        raise SystemExit(f"{len(args.graphs)} graphs and {len(args.names)} names")
    if len(set(args.names)) != len(args.names):
        raise SystemExit("run names repeat")

    import numpy as np
    import pandas as pd

    order = sorted(range(len(args.names)), key=lambda i: args.names[i])
    names = [args.names[i] for i in order]
    reference, graphs = None, []
    for i in order:
        cells, graph = read_graph(args.graphs[i])
        if reference is None:
            reference = cells
        elif not cells.equals(reference):
            if set(cells) != set(reference):
                raise SystemExit(f"the graph of {args.names[i]} holds other cells than that of {names[0]}")
            position = pd.Series(np.arange(len(cells)), index=cells).reindex(reference).to_numpy()
            graph = graph[position][:, position]
        graphs.append(graph)
    values = np.eye(len(names))
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            values[i, j] = values[j, i] = agreement(graphs[i], graphs[j])
    table = pd.DataFrame(values, index=pd.Index(names, name="run"), columns=names)
    table.round(4).to_csv(f"{args.prefix}.knn_agreement.csv")
    heatmap(table, f"{args.prefix}.knn_agreement.svg")
    off = values[~np.eye(len(names), dtype=bool)]
    summary = {
        "step": "knn_agreement",
        "n_runs": len(names),
        "n_obs": int(len(reference)),
        "names": names,
        "min": float(off.min()) if off.size else None,
        "mean": float(off.mean()) if off.size else None,
        "versions": versions("anndata", "scipy", "matplotlib"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.knn_agreement.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
