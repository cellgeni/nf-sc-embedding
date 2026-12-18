"""Copy the PBMC10K run's figures and numbers into the documentation site.

    python3 collect_figures.py <outdir> <docs>

For every run in <outdir>/index/embeddings.csv: its UMAP coloured by cell type (plots/celltype/<run>.png) goes to
<docs>/assets/pbmc10k/<modality>.<run>.png, and the side-by-side figure (plots/celltype.png) of each folder that holds
one modality to <docs>/assets/pbmc10k/<modality>.compare.png. The runs on each modality's own cells are taken when the
run has them (--multiome_mode independent or all), else those on the shared cells. The embedding step's numbers (route, step, components, parameters,
device, runtime, versions) go to <docs>/_data/pbmc10k.json, keyed by modality and run, which the method pages read as
site.data.pbmc10k.<modality>.<run>.
"""

import csv
import json
import shutil
import sys
from pathlib import Path

COLOR = "celltype"


def main(outdir: Path, docs: Path) -> None:
    assets = docs / "assets" / "pbmc10k"
    assets.mkdir(parents=True, exist_ok=True)
    with open(outdir / "index" / "embeddings.csv", newline="") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise SystemExit(f"no runs in {outdir}/index/embeddings.csv")
    own = [r for r in rows if ".shared." not in r["dataset"]]
    rows = own or rows
    modalities = {}
    for row in rows:
        modalities.setdefault(row["dir"], set()).add(row["modality"])

    numbers: dict = {}
    for row in sorted(rows, key=lambda r: (r["modality"], r["run"])):
        folder = outdir / row["dir"]
        listing = json.loads((folder / "embeddings" / "embeddings.json").read_text())
        entry = next((e for e in listing["entries"] if e["name"] == row["run"]), None)
        if entry is None:
            raise SystemExit(f"run {row['run']} is not in {folder}/embeddings/embeddings.json")
        summary = entry["steps"][-1]  # the embedding step; the steps before it select and normalise
        figure = folder / "plots" / COLOR / f"{row['run']}.png"
        target = assets / f"{row['modality']}.{row['run']}.png"
        shutil.copyfile(figure, target)
        numbers.setdefault(row["modality"], {})[row["run"]] = {
            "route": row["route"],
            "key": row["key"],
            "step": summary["step"],
            "n_obs": listing["n_obs"],
            "n_dims": entry["n_dims"],
            "params": summary.get("params", {}),
            "device": summary.get("device"),
            "runtime_s": summary.get("runtime_s"),
            "versions": summary.get("versions", {}),
            "figure": f"assets/pbmc10k/{target.name}",
        }
        compare = folder / "plots" / f"{COLOR}.png"
        if compare.exists() and len(modalities[row["dir"]]) == 1:
            shutil.copyfile(compare, assets / f"{row['modality']}.compare.png")

    data = docs / "_data"
    data.mkdir(exist_ok=True)
    (data / "pbmc10k.json").write_text(json.dumps(numbers, indent=2, sort_keys=True) + "\n")
    runs = sum(len(v) for v in numbers.values())
    print(f"{runs} runs: figures in {assets}, numbers in {data / 'pbmc10k.json'}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    main(Path(sys.argv[1]), Path(sys.argv[2]))
