#!/usr/bin/env python3
"""The scib-metrics table of one dataset, from the per-run scores of scibmetrics/benchmark.

--names, in the order of --scores and --summaries, names each file's row: a pipeline that scores an embedding once
for several runs gives its file once per run. Without it, each file's own run column is used.

Checks that every run was scored on the same cells (the summaries' cell digests), then writes <prefix>.scib.csv: one
row per run, one column per metric, and the aggregates scib-metrics reports (Bio conservation and Batch correction
are the means of their metrics, Total = 0.6 x Bio + 0.4 x Batch), all unscaled so that numbers compare across
datasets; and <prefix>.scib.svg, scib-metrics' results table of the same unscaled values, or a plain table for a
single run or when scib-metrics cannot draw it.

A metric a run was not scored on is left empty, and so is an aggregate with no metric: a dataset without cell labels
has only label-free batch-correction metrics, and one whose labelled cells are all in one batch only bio-conservation
ones; neither has a Total. Rows are sorted by Total, then by the aggregates.

The figure is not min-max scaled: with the few runs a dataset usually has, scaling turns every metric into 0 or 1
(two runs) or blanks it (one run), and its totals then disagree with the CSV. scib-metrics colours each metric
relative to the other runs, which needs at least two.
"""

import argparse
import json
import logging
import sys

log = logging.getLogger("collect")
TYPES = ("Bio conservation", "Batch correction")


def draw_scib_table(wide, types, path):
    """scib-metrics' own figure, fed the collected results (its private fields, as tic-4101's plot_scib.py did)."""
    import pandas as pd
    from scib_metrics.benchmark import BatchCorrection, Benchmarker, BioConservation

    results = wide.T.copy()
    results["Metric Type"] = pd.Series(types)
    present = set(types.values())
    bm = Benchmarker(None, None, None, [None],
                     bio_conservation_metrics=BioConservation() if TYPES[0] in present else None,
                     batch_correction_metrics=BatchCorrection() if TYPES[1] in present else None)
    bm._results = results
    bm._embedding_obsm_keys = list(wide.index)
    bm._benchmarked = True
    table = bm.plot_results_table(min_max_scale=False, show=False)
    table.figure.savefig(path, bbox_inches="tight")


def draw_plain_table(table, types, path):
    """One row per metric (then the aggregates) and one column per run."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    shown = table.T
    cells = [[types.get(metric, "Aggregate score"), *("" if value != value else f"{value:.2f}" for value in row)]
             for metric, row in zip(shown.index, shown.values)]
    fig, ax = plt.subplots(figsize=(4 + 1.2 * shown.shape[1], 0.3 * (shown.shape[0] + 1)))
    ax.axis("off")
    grid = ax.table(cellText=cells, rowLabels=list(shown.index), colLabels=["", *shown.columns], loc="center")
    grid.auto_set_column_width(list(range(shown.shape[1] + 1)))
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--scores", required=True, nargs="+", help="per-run scores (CSV)")
    parser.add_argument("--summaries", nargs="*", default=[], help="per-run summaries (JSON), to check the cells")
    parser.add_argument("--names", nargs="*", default=[],
                        help="the run of each scores file, in the same order (default: the file's own run column)")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    if args.names and len(args.names) != len(args.scores):
        raise SystemExit(f"{len(args.names)} names for {len(args.scores)} scores files")
    if args.names and args.summaries and len(args.summaries) != len(args.names):
        raise SystemExit(f"{len(args.names)} names for {len(args.summaries)} summaries")
    if len(set(args.names)) != len(args.names):
        raise SystemExit(f"run names repeat: {args.names}")

    import pandas as pd

    digests = {}
    for i, path in enumerate(args.summaries):
        with open(path) as handle:
            summary = json.load(handle)
        digests[args.names[i] if args.names else summary["run"]] = summary["cells_sha256"]
    if len(set(digests.values())) > 1:
        raise SystemExit(f"runs were scored on different cells: {digests}")
    if args.summaries:
        log.info("%s cells scored, %s metrics; %s cells have a label", summary.get("n_cells"),
                 summary.get("metrics", "all"), summary.get("n_labelled"))

    frames = [pd.read_csv(p) for p in args.scores]
    for name, frame in zip(args.names, frames):
        frame["run"] = name
    long = pd.concat(frames, ignore_index=True)
    types = long.drop_duplicates("metric").set_index("metric")["type"].to_dict()
    wide = long.pivot(index="run", columns="metric", values="value")
    metrics = [m for t in TYPES for m in wide.columns if types[m] == t]
    wide = wide[metrics]
    table = wide.copy()
    for kind in TYPES:
        columns = [m for m in metrics if types[m] == kind]
        table[kind] = wide[columns].mean(axis=1) if columns else float("nan")
    table["Total"] = 0.6 * table["Bio conservation"] + 0.4 * table["Batch correction"]
    table = table.sort_values(["Total", *TYPES], ascending=False, na_position="last")
    table.index.name = "run"
    table.to_csv(f"{args.prefix}.scib.csv")

    if table.shape[0] < 2:
        draw_plain_table(table, types, f"{args.prefix}.scib.svg")
    else:
        try:
            draw_scib_table(wide.loc[table.index], types, f"{args.prefix}.scib.svg")
        except Exception as error:  # the private fields may move between scib-metrics releases
            log.warning("scib-metrics could not draw the table (%s): drawing a plain one", error)
            draw_plain_table(table, types, f"{args.prefix}.scib.svg")
    log.info("%d runs, %d metrics", table.shape[0], len(metrics))
    return 0


if __name__ == "__main__":
    sys.exit(main())
