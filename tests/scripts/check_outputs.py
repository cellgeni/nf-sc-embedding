#!/usr/bin/env python3
"""Checks a results folder against the pipeline's output contract (standard library only: login and head nodes have no
numpy). The pipeline tests (tests/main.nf.test) run it on every test profile; it also checks a real run's results.

For every folder with obs_names.txt and embeddings/ (a unit: a dataset's own cells, or a shared folder):
- embeddings/, neighbors/, lowdim/ and processed/ hold only CSV and JSON files at their top, plus the subfolders
  runs/ (embeddings), connectivities/ and distances/ (neighbors), umap/ and tsne/ (lowdim) and tasks/ (processed);
- a shared folder (one holding <name>.shared.<modality>.h5ad) has no slim object (*.embeddings.h5ad); its listing's
  gex and atac routes cover the modalities of its objects; its datasets' index/datasets.csv rows name those objects as
  adata, and their index/embeddings.csv rows name them as embeddings and adata; a multiome route's rows are only in
  shared folders, and their index/embeddings.csv rows are the gex dataset's; with scib, scib/<name>.shared.scib.csv
  has a row per listed run;
- any other folder has exactly one slim object, <id>.embeddings.h5ad, and one counts object;
- embeddings/embeddings.csv: header name,key,route,task,processed,...,n_dims,n_missing,device,runtime_s; no UMAP or
  t-SNE rows;
  each row's embeddings/runs/<name>.npy has obs_names.txt's number of rows; processed is empty exactly when the run
  reads the counts object (normalize none) or is multiome (its inputs are other runs'), and otherwise names a file
  processed/tasks/<processed>.h5ad;
- processed/processed.csv: header name,steps,...; one row per processed/tasks/*.h5ad, the files the embeddings name;
- models/ holds only tasks/, whose folders (one per task that trained a generative model) each hold model.pt and no
  folder; every row of a generative model's route (gex:scvi, gex:scanvi, gex:resolvi, gex:scviva, atac:peakvi,
  multiome:multivi) names a task with a folder there, except from embeddings (no models);
- embeddings/embeddings.json: each entry has its CSV row's fields, source, source_key and steps (a list);
- neighbors/neighbors.csv: header name,embedding,task,...,n_missing,device,runtime_s; each row's
  neighbors/connectivities/<name>.npz and neighbors/distances/<name>.npz are n x n;
- for each --lowdim method (umap, tsne) with lowdim/<method>/*.npy, lowdim/<method>.csv, header
  name,key,embedding,task,...,n_dims,n_missing,..., a row per numpy file, each of obs_names.txt's number of rows and 2
  columns, and PNG figures in plots/<method>/; no lowdim/<method>.csv without them;
- plots/ holds only the folders umap/, tsne/ and spatial/; plots/spatial/ holds only PNG files, and with --lowdim a
  folder with a spatial route's run (gex:resolvi, gex:scviva, gex:banksy: its cells have coordinates) has at least
  one;
Across the results:
- every dataset of index/datasets.csv has embeddings in index/embeddings.csv, its dir is a folder, and no folder is
  left without a dataset;
- index/embeddings.csv's embedding_npy, connectivities_npz, distances_npz, umap_npy and tsne_npy point at existing
  files in those subfolders;
- index/processed.csv lists every processed file (h5ad pointing at existing files), and nothing else;
- index/models.csv lists every published model folder (model pointing at it), and nothing else;
- runs.csv, at the top: header run,route,datasets,steps,...; every run of index/embeddings.csv has a row whose
  parameters are the run's params (from embeddings: a row with its dataset among its datasets);
- with index/knn_agreement.csv, each folder with two or more runs has scib/<unit>.knn_agreement.csv (and its .svg): a
  run column, then a column per run, both in name order, the folder's listed runs, with values in [0, 1] and 1 on
  the diagonal; the index lists every such table, and nothing else;
- report.html, when present, is an HTML page.
Prints one line per folder and "CHECK FAILED: ..." for each problem; exits 1 if any.

    python3 tests/scripts/check_outputs.py <results folder>
"""

import ast
import csv
import json
import struct
import sys
import zipfile
from pathlib import Path

problems = []


def fail(message):
    problems.append(message)
    print(f"CHECK FAILED: {message}")


def npy_shape(handle):
    """The shape of an .npy stream, from its header."""
    magic = handle.read(6)
    if magic != b"\x93NUMPY":
        raise ValueError("not an npy file")
    major = handle.read(2)[0]
    size = struct.unpack("<H" if major == 1 else "<I", handle.read(2 if major == 1 else 4))[0]
    header = ast.literal_eval(handle.read(size).decode("latin1"))
    return header, tuple(header["shape"])


def npz_matrix_shape(path):
    """The shape of a scipy.sparse.save_npz matrix: the values of its shape.npy."""
    with zipfile.ZipFile(path) as z, z.open("shape.npy") as f:
        header, shape = npy_shape(f)
        count = shape[0] if shape else 1
        fmt = {"<i8": "q", "<i4": "i"}[header["descr"]]
        return struct.unpack(f"<{count}{fmt}", f.read(struct.calcsize(fmt) * count))


def read_csv(path):
    with open(path, newline="") as f:
        reader = csv.reader(f)
        header = next(reader)
        return header, [dict(zip(header, row)) for row in reader]


def check_header(path, header, first, last):
    if header[: len(first)] != first or header[-len(last):] != last:
        fail(f"{path}: header {','.join(header)} is not {','.join(first)},...,{','.join(last)}")


SUBFOLDERS = {"embeddings": {"runs"}, "neighbors": {"connectivities", "distances"}, "lowdim": {"umap", "tsne"},
              "processed": {"tasks"}}
LOWDIM = ("umap", "tsne")


def check_layout(folder):
    """Only CSV and JSON files, and the agreed subfolders, at the top of the four array folders."""
    for name, subfolders in SUBFOLDERS.items():
        top = folder / name
        if not top.is_dir():
            continue
        for entry in sorted(top.iterdir()):
            if entry.is_dir():
                if entry.name not in subfolders:
                    fail(f"{entry}: unexpected subfolder")
                elif any(e.is_dir() for e in entry.iterdir()):
                    fail(f"{entry}: holds a folder")
            elif entry.suffix not in (".csv", ".json"):
                fail(f"{entry}: not a CSV or JSON file at the top of {name}/")


MODEL_ROUTES = {"gex:scvi", "gex:scanvi", "gex:resolvi", "gex:scviva", "atac:peakvi", "multiome:multivi"}
SPATIAL_ROUTES = {"gex:resolvi", "gex:scviva", "gex:banksy"}


def check_models(folder, rows, from_embeddings):
    """models/: tasks/ only, a folder per trained model with model.pt; the model routes' tasks among them."""
    top = folder / "models"
    trained = set()
    if top.is_dir():
        for entry in sorted(top.iterdir()):
            if entry.name != "tasks" or not entry.is_dir():
                fail(f"{entry}: not models/tasks/")
        tasks_dir = top / "tasks"
        for task in sorted(tasks_dir.iterdir()) if tasks_dir.is_dir() else []:
            if not task.is_dir():
                fail(f"{task}: a file in models/tasks/")
                continue
            trained.add(task.name)
            if not (task / "model.pt").is_file():
                fail(f"{task}: no model.pt")
            if any(e.is_dir() for e in task.iterdir()):
                fail(f"{task}: holds a folder")
    expected = set() if from_embeddings else {r["task"] for r in rows if r["route"] in MODEL_ROUTES}
    if expected - trained:
        fail(f"{folder}/models/tasks: no folder for {sorted(expected - trained)}")
    if from_embeddings and trained:
        fail(f"{folder}/models: models in a launch from embeddings")
    return trained


def check_dataset(folder, from_embeddings=False):
    check_layout(folder)
    cells = (folder / "obs_names.txt").read_text().splitlines()
    n = len(cells)
    summary = [f"{folder}: {n} cells"]

    path = folder / "embeddings" / "embeddings.csv"
    header, rows = read_csv(path)
    check_header(path, header, ["name", "key", "route", "task", "processed"],
                 ["n_dims", "n_missing", "device", "runtime_s"])
    named = set()
    for row in rows:
        # from an embeddings sheet, rows keep their route but have no steps, parameters or processed matrix
        multiome = row["route"].startswith("multiome:")
        reads_counts = (from_embeddings or row.get("normalize") == "none" or row["route"] == "external"
                        or multiome)
        if row.get("normalize", "") == "" and not reads_counts:
            fail(f"{path}: {row['name']} has no normalize value")
        if reads_counts != (row["processed"] == ""):
            fail(f"{path}: {row['name']} (normalize {row.get('normalize')}) has processed '{row['processed']}'")
        if row["processed"]:
            named.add(row["processed"])
            if not (folder / "processed" / "tasks" / f"{row['processed']}.h5ad").exists():
                fail(f"{folder}/processed/tasks/{row['processed']}.h5ad missing ({row['name']})")
        if row["key"].startswith(("X_umap", "X_tsne")):
            fail(f"{path}: UMAP or t-SNE row {row['name']}")
        array = folder / "embeddings" / "runs" / f"{row['name']}.npy"
        with open(array, "rb") as f:
            shape = npy_shape(f)[1]
        if shape[0] != n or str(shape[1]) != row["n_dims"]:
            fail(f"{array}: shape {shape}, not ({n}, {row['n_dims']})")
    listing = json.loads((folder / "embeddings" / "embeddings.json").read_text())
    entries = listing["entries"] if isinstance(listing, dict) else listing
    for entry in entries:
        missing = [k for k in header + ["source", "source_key", "steps"] if k not in entry]
        if missing or not isinstance(entry.get("steps"), list):
            fail(f"{folder}/embeddings/embeddings.json: {entry.get('name')} lacks {missing or 'a steps list'}")
    tasks = {}
    for row in rows:
        tasks.setdefault(row["task"], []).append(row["name"])
    shared = [names for names in tasks.values() if len(names) > 1]
    summary.append(f"{len(rows)} embeddings, {len(tasks)} tasks" + (f" (shared: {shared})" if shared else ""))
    params = header[5:-4]
    empty = sum(1 for row in rows for p in params if row[p] == "")
    summary.append(f"{len(params)} parameter columns, {empty} empty cells")

    tasks_dir = folder / "processed" / "tasks"
    files = {p.stem for p in tasks_dir.glob("*.h5ad")} if tasks_dir.is_dir() else set()
    if files != named:
        fail(f"{folder}/processed: files {sorted(files)}, but the embeddings name {sorted(named)}")
    if named:
        path = folder / "processed" / "processed.csv"
        header, listed = read_csv(path)
        if header[:2] != ["name", "steps"]:
            fail(f"{path}: header {','.join(header)} does not start with name,steps")
        if sorted(r["name"] for r in listed) != sorted(named):
            fail(f"{path}: rows {[r['name'] for r in listed]}, not {sorted(named)}")
        described = ", ".join(f"{r['name']} ({r['steps']})" for r in listed)
        summary.append(f"processed {described}")
    elif (folder / "processed").exists():
        fail(f"{folder}/processed exists, but no embedding read a processed matrix")
    trained = check_models(folder, rows, from_embeddings)
    if trained:
        summary.append(f"models {', '.join(sorted(trained))}")

    path = folder / "neighbors" / "neighbors.csv"
    header, graphs = read_csv(path)
    check_header(path, header, ["name", "embedding", "task"], ["n_missing", "device", "runtime_s"])
    if sorted(g["name"] for g in graphs) != sorted(r["name"] for r in rows):
        fail(f"{path}: rows {[g['name'] for g in graphs]} are not the embeddings' {[r['name'] for r in rows]}")
    for g in graphs:
        for kind in ("connectivities", "distances"):
            npz = folder / "neighbors" / kind / f"{g['name']}.npz"
            shape = npz_matrix_shape(npz)
            if tuple(shape) != (n, n):
                fail(f"{npz}: shape {tuple(shape)}, not ({n}, {n})")
    summary.append(f"{len(graphs)} graphs")

    plots = folder / "plots"
    for entry in sorted(plots.iterdir()) if plots.is_dir() else []:
        if not entry.is_dir() or entry.name not in LOWDIM + ("spatial",):
            fail(f"{entry}: plots/ holds only the folders umap/, tsne/ and spatial/")
    visualised = False
    for method in LOWDIM:
        arrays = sorted((folder / "lowdim" / method).glob("*.npy"))
        path = folder / "lowdim" / f"{method}.csv"
        if arrays and not path.exists():
            fail(f"{folder}: lowdim/{method}/*.npy without lowdim/{method}.csv")
        if not arrays:
            if path.exists():
                fail(f"{path}: no lowdim/{method}/*.npy")
            continue
        visualised = True
        if sorted(a.stem for a in arrays) != sorted(r["name"] for r in rows):
            fail(f"{folder}/lowdim/{method}: {[a.stem for a in arrays]}, not the embeddings' {[r['name'] for r in rows]}")
        for array in arrays:
            with open(array, "rb") as f:
                shape = npy_shape(f)[1]
            if tuple(shape) != (n, 2):
                fail(f"{array}: shape {tuple(shape)}, not ({n}, 2)")
        if path.exists():
            header, listed = read_csv(path)
            check_header(path, header, ["name", "key", "embedding", "task"],
                         ["n_dims", "n_missing", "device", "runtime_s"])
            if sorted(r["name"] for r in listed) != sorted(a.stem for a in arrays):
                fail(f"{path}: rows {sorted(r['name'] for r in listed)}, numpy files {[a.stem for a in arrays]}")
        if not list((plots / method).rglob("*.png")):
            fail(f"{folder}: lowdim/{method}/ but no figures in plots/{method}/")
        summary.append(f"{len(arrays)} {'UMAPs' if method == 'umap' else 't-SNEs'}")
    if not visualised:
        summary.append("no UMAPs or t-SNEs")
    spatial_dir = plots / "spatial"
    figures = sorted(spatial_dir.iterdir()) if spatial_dir.is_dir() else []
    for figure in figures:
        if figure.suffix != ".png" or not figure.is_file():
            fail(f"{figure}: not a PNG file in plots/spatial/")
    if visualised and not figures and any(r["route"] in SPATIAL_ROUTES for r in rows):
        fail(f"{folder}: spatial runs, but no figures on the coordinates in plots/spatial/")
    if figures:
        summary.append(f"{len(figures)} spatial figures")
    print(", ".join(summary))


def check_agreement(folder, unit, names):
    """A folder's kNN agreement table, when it has two or more runs (see the module docstring); its path or None."""
    table = folder / "scib" / f"{unit}.knn_agreement.csv"
    if len(names) < 2:
        if table.exists():
            fail(f"{table}: a folder with {len(names)} run")
        return None
    if not table.exists() or not table.with_suffix(".svg").exists():
        fail(f"{folder}/scib: no {table.name} and its figure")
        return None
    header, rows = read_csv(table)
    if header != ["run"] + sorted(names) or [r["run"] for r in rows] != sorted(names):
        fail(f"{table}: runs {header[1:]}, listing {sorted(names)}")
        return table
    for r in rows:
        for name in names:
            value = float(r[name])
            if not 0 <= value <= 1 or (name == r["run"] and abs(value - 1) > 1e-6):
                fail(f"{table}: {r['run']}, {name}: {value}")
    return table


def check_unit(results, folder, datasets, index_rows, scib, agreements):
    """The shared-folder, slim-object and agreement rules of one folder (see the module docstring)."""
    rel = str(folder.relative_to(results))
    objects = sorted(folder.glob("*.shared.*.h5ad"))
    slim = sorted(folder.glob("*.embeddings.h5ad"))
    mine = [d for d in datasets if d["dir"] == rel]
    if agreements is not None and mine:
        unit = mine[0]["id"].rsplit(".", 1)[0] if objects else mine[0]["id"]
        _, listed = read_csv(folder / "embeddings" / "embeddings.csv")
        table = check_agreement(folder, unit, [r["name"] for r in listed])
        if table:
            agreements.append(table)
    if not objects:
        if len(slim) != 1:
            fail(f"{folder}: {len(slim)} slim objects")
        if len(mine) != 1:
            fail(f"{folder}: {len(mine)} datasets in index/datasets.csv")
        _, listed = read_csv(folder / "embeddings" / "embeddings.csv")
        joint = [r["name"] for r in listed if r["route"].startswith("multiome:")]
        if joint:
            fail(f"{folder}/embeddings/embeddings.csv: multiome runs {joint} in a folder of one dataset")
        return "own cells"
    if slim:
        fail(f"{folder}: a shared folder with a slim object {[p.name for p in slim]}")
    modalities = sorted(p.name.split(".")[-2] for p in objects)
    _, listed = read_csv(folder / "embeddings" / "embeddings.csv")
    routed = sorted({r["route"].split(":")[0] for r in listed} - {"multiome"})
    if routed != modalities:
        fail(f"{folder}/embeddings/embeddings.csv: routes of {routed}, objects of {modalities}")
    for d in mine:
        expected = folder / f"{d['id']}.h5ad"
        if Path(d["adata"]).resolve() != expected.resolve() or not expected.exists():
            fail(f"index/datasets.csv: {d['id']} adata {d['adata']}, not {expected}")
    for r in [r for r in index_rows if r["dir"] == rel]:
        expected = folder / f"{r['dataset']}.h5ad"
        if r["route"].startswith("multiome:") and (r["modality"] != "gex" or not r["dataset"].endswith(".shared.gex")):
            fail(f"index/embeddings.csv: multiome run {r['id']} in {r['dataset']} ({r['modality']}), not a gex dataset")
        if any(Path(r[c]).resolve() != expected.resolve() for c in ("embeddings", "adata")):
            fail(f"index/embeddings.csv: {r['id']} embeddings {r['embeddings']}, adata {r['adata']}, not {expected}")
    tables = sorted((folder / "scib").glob("*.scib.csv")) if scib else []
    if tables:
        unit = mine[0]["id"].rsplit(".", 1)[0] if mine else "?"
        if [t.name for t in tables] != [f"{unit}.scib.csv"]:
            fail(f"{folder}/scib: tables {[t.name for t in tables]}, not {unit}.scib.csv")
        _, scored = read_csv(tables[0])
        if sorted(s["run"] for s in scored) != sorted(r["name"] for r in listed):
            fail(f"{tables[0]}: runs {sorted(s['run'] for s in scored)}, listing {sorted(r['name'] for r in listed)}")
    return f"shared ({', '.join(modalities)}" + (f", scib {tables[0].name}" if tables else "") + ")"


def main(results):
    results = Path(results)
    folders = sorted({p.parent for p in results.rglob("obs_names.txt") if (p.parent / "embeddings").is_dir()})
    if not folders:
        fail(f"{results}: no dataset folder")
    absent = [p for p in ("runs.csv", "index/datasets.csv", "index/embeddings.csv") if not (results / p).exists()]
    if absent:
        fail(f"{results}: no {', '.join(absent)}")
        return 1
    runs_header, runs = read_csv(results / "runs.csv")
    if runs_header[:4] != ["run", "route", "datasets", "steps"]:
        fail(f"runs.csv header starts {runs_header[:4]}")
    # a launch from embeddings writes no steps (the pipeline did not compute the embeddings)
    from_embeddings = all(not r["steps"] for r in runs)
    _, datasets = read_csv(results / "index" / "datasets.csv")
    header, rows = read_csv(results / "index" / "embeddings.csv")
    scib = (results / "index" / "scib.csv").exists()
    agreements = [] if (results / "index" / "knn_agreement.csv").exists() else None
    for folder in folders:
        try:
            check_dataset(folder, from_embeddings)
            print(f"  {folder.relative_to(results)}: {check_unit(results, folder, datasets, rows, scib, agreements)}")
        except (OSError, KeyError, ValueError, StopIteration) as error:
            fail(f"{folder}: {type(error).__name__}: {error}")
    if agreements is not None:
        _, indexed = read_csv(results / "index" / "knn_agreement.csv")
        listed = sorted(Path(r["table"]).resolve() for r in indexed)
        if listed != sorted(p.resolve() for p in agreements):
            fail(f"index/knn_agreement.csv lists {len(listed)} tables, but {len(agreements)} folders have one")
    report = results / "report.html"
    if report.exists() and not report.read_text(errors="replace")[:200].lower().startswith("<!doctype html>"):
        fail(f"{report}: not an HTML page")
    embedded = {r["dataset"] for r in rows}
    unembedded = sorted(d["id"] for d in datasets if d["id"] not in embedded)
    if unembedded:
        fail(f"index/datasets.csv: datasets without embeddings {unembedded}")
    dirs = {d["dir"] for d in datasets}
    absent = sorted(d for d in dirs if not (results / d).is_dir())
    if absent:
        fail(f"index/datasets.csv: folders {absent} do not exist")
    empty = sorted(str(f.relative_to(results)) for f in folders if str(f.relative_to(results)) not in dirs)
    if empty:
        fail(f"folders {empty} have no dataset in index/datasets.csv")
    # params: key=value pairs joined by ';', each in the run's listing row; a full run's rows all have some
    if "params" not in header:
        fail("index/embeddings.csv has no params column")
    listings = {}
    for r in rows:
        if "params" not in r:
            break
        if not r["params"] and not from_embeddings:
            fail(f"index/embeddings.csv: {r['id']} has no params")
        pairs = dict(p.split("=", 1) for p in r["params"].split(";") if p)
        if r["params"] and ";".join(f"{k}={pairs[k]}" for k in sorted(pairs)) != r["params"]:
            fail(f"index/embeddings.csv: {r['id']} params not sorted: {r['params']}")
        path = results / r["dir"] / "embeddings" / "embeddings.csv"
        listing = listings.setdefault(path, {x["name"]: x for x in read_csv(path)[1]})
        shown = listing.get(r["run"], {})
        wrong = {k: (v, shown.get(k)) for k, v in pairs.items() if shown.get(k) != v}
        if wrong:
            fail(f"{path}: {r['run']} shows {wrong} (params, listing)")
        mine = [x for x in runs if x["run"] == r["run"]
                and (not from_embeddings or r["dataset"] in x["datasets"].split(";"))]
        if len(mine) != 1:
            fail(f"runs.csv: {len(mine)} rows for {r['id']}")
        elif {k: v for k, v in mine[0].items() if k not in runs_header[:4] and v} != {k: v for k, v in pairs.items() if v}:
            fail(f"runs.csv: {r['run']}'s parameters differ from {r['id']}'s params")
    where = {"embedding_npy": "embeddings/runs", "connectivities_npz": "neighbors/connectivities",
             "distances_npz": "neighbors/distances", "umap_npy": "lowdim/umap", "tsne_npy": "lowdim/tsne"}
    for column, sub in where.items():
        if column not in header:
            fail(f"index/embeddings.csv has no {column} column")
            continue
        given = [r for r in rows if r[column]]
        if column not in ("umap_npy", "tsne_npy") and len(given) != len(rows):
            fail(f"index/embeddings.csv: {len(rows) - len(given)} rows without {column}")
        absent = [r[column] for r in given if not Path(r[column]).exists()]
        if absent:
            fail(f"index/embeddings.csv: {len(absent)} {column} files missing, e.g. {absent[0]}")
        elsewhere = [r[column] for r in given
                     if Path(r[column]).parent != Path(r[column]).parents[2] / sub or Path(r[column]).stem != r["run"]]
        if elsewhere:
            fail(f"index/embeddings.csv: {len(elsewhere)} {column} files not <dir>/{sub}/<run>, e.g. {elsewhere[0]}")
    files = sorted(results.rglob("processed/tasks/*.h5ad"))
    index = results / "index" / "processed.csv"
    if index.exists() and index.stat().st_size == 0 and files:
        fail(f"index/processed.csv is empty, but {len(files)} processed files are published")
    elif files or (index.exists() and index.stat().st_size):
        header, listed = read_csv(index)
        for column in ("id", "dataset", "dir", "task", "steps", "h5ad"):
            if column not in header:
                fail(f"index/processed.csv has no {column} column")
        if sorted(Path(r["h5ad"]).resolve() for r in listed) != sorted(p.resolve() for p in files):
            fail(f"index/processed.csv lists {len(listed)} files, but {len(files)} are published")
    models = sorted(p for p in results.rglob("models/tasks/*") if p.is_dir())
    index = results / "index" / "models.csv"
    if models and not index.exists():
        fail(f"index/models.csv missing, but {len(models)} models are published")
    elif index.exists() and index.stat().st_size:
        header, listed = read_csv(index)
        for column in ("id", "dataset", "dir", "task", "step", "model"):
            if column not in header:
                fail(f"index/models.csv has no {column} column")
        if sorted(Path(r["model"]).resolve() for r in listed) != sorted(p.resolve() for p in models):
            fail(f"index/models.csv lists {len(listed)} models, but {len(models)} are published")
    print(f"{results}: {len(folders)} folders, {len(runs)} runs, {len(rows)} index rows, "
          f"{len(files)} processed files, {len(models)} models, "
          f"{len(problems)} problems")
    return 1 if problems else 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__.rsplit("\n\n", 1)[-1])
    sys.exit(main(sys.argv[1]))
