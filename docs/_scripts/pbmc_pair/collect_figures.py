"""Copy the PBMC pair run's figures and numbers into the documentation site.

    python3 collect_figures.py <outdir> <docs>

From the pooled dataset's folder (pbmc_pair.gex in index/datasets.csv): each run's UMAP coloured by sample and by
cell type (plots/umap/<colour>/<run>.png) goes to <docs>/assets/pbmc_pair/<run>.<colour>.png. Its scib table, the kNN
agreement of its runs and each run's steps (device and runtime of each) go to <docs>/_data/pbmc_pair.json, with each
sample's scib table (one batch: bio conservation only), which the batch-correction pages read as site.data.pbmc_pair.
"""

import csv
import json
import shutil
import sys
from pathlib import Path

COLOURS = ("sample", "celltype")
POOLED = "pbmc_pair.gex"


def rows(path: Path) -> list:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def scores(table: Path) -> dict:
    """A scib table as {run: {metric: value}}, rounded to 3 digits; {} when the folder has none."""
    if not table.exists():
        return {}
    return {r["run"]: {k: round(float(v), 3) for k, v in r.items() if k != "run" and v != ""} for r in rows(table)}


def main(outdir: Path, docs: Path) -> None:
    datasets = {d["id"]: d for d in rows(outdir / "index" / "datasets.csv")}
    if POOLED not in datasets:
        raise SystemExit(f"no {POOLED} in {outdir}/index/datasets.csv")
    pooled = datasets[POOLED]
    folder = outdir / pooled["dir"]
    assets = docs / "assets" / "pbmc_pair"
    assets.mkdir(parents=True, exist_ok=True)

    listing = json.loads((folder / "embeddings" / "embeddings.json").read_text())
    table = scores(folder / "scib" / f"{POOLED}.scib.csv")
    agreement = {r["run"]: {k: round(float(v), 3) for k, v in r.items() if k != "run"}
                 for r in rows(folder / "scib" / f"{POOLED}.knn_agreement.csv")}
    runs = {}
    for entry in listing["entries"]:
        run = entry["name"]
        figures = {}
        for colour in COLOURS:
            source = folder / "plots" / "umap" / colour / f"{run}.png"
            if source.exists():
                target = assets / f"{run}.{colour}.png"
                shutil.copyfile(source, target)
                figures[colour] = f"assets/pbmc_pair/{target.name}"
        runs[run] = {
            "route": entry["route"],
            "steps": " → ".join(s["step"] for s in entry["steps"]),
            "devices": {s["step"]: s.get("device") or "cpu" for s in entry["steps"]},
            # the engine of the step that sets the run apart: the regression when there is one, else the last step
            "device": next((s.get("device") for s in entry["steps"] if s["step"] == "regress"),
                           entry["steps"][-1].get("device")) or "cpu",
            "runtime_s": {s["step"]: s.get("runtime_s") for s in entry["steps"]},
            "n_dims": entry["n_dims"],
            "figures": figures,
            "scib": table.get(run, {}),
        }
    samples = {}
    for d in datasets.values():
        if d["name"] != "pbmc_pair" and d["modality"] == "gex" and ".shared." not in d["id"]:
            samples[d["name"]] = {"n_obs": int(d["n_obs"]), "n_labels": int(d.get("n_labels") or 0),
                                  "scib": scores(outdir / d["dir"] / "scib" / f"{d['id']}.scib.csv")}
    numbers = {
        "n_obs": int(pooled["n_obs"]),
        "n_batches": int(pooled["n_batches"]),
        "n_labels": int(pooled.get("n_labels") or 0),
        "runs": runs,
        "agreement": agreement,
        "samples": samples,
    }
    data = docs / "_data"
    data.mkdir(exist_ok=True)
    (data / "pbmc_pair.json").write_text(json.dumps(numbers, indent=2, sort_keys=True, ensure_ascii=False) + "\n")
    print(f"{len(runs)} runs of {POOLED}: figures in {assets}, numbers in {data / 'pbmc_pair.json'}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    main(Path(sys.argv[1]), Path(sys.argv[2]))
