"""Copy the biVI page's run (docs/_scripts/bivi/run.sh) into the documentation site.

    python3 collect_figures.py <outdir> <docs>

PBMC10K's four runs side by side, coloured by cell type, in the order of RUNS (scVI, then biVI's three modes), go to
<docs>/assets/bivi/pbmc10k.celltype.png, drawn by the pipeline's plot script (SCANPY_PLOTEMBEDDING's, with VISUALISE's
arguments and two panels per row) from the sample folder's lowdim/umap/<run>.npy. Each run's embedding step on PBMC10K
and on the pooled pair (mode, components, device, GPU, epochs, skipped steps, runtime, versions), the pooled pair's
scib table and kNN agreement, and each sample's scib table (one batch: bio conservation only) go to
<docs>/_data/bivi.json, which the biVI page reads as site.data.bivi.
"""

import csv
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

RUNS = ("scvi", "bivi", "bivi_extrinsic", "bivi_constitutive")
SAMPLE = "pbmc10k.gex"
POOLED = "pbmc_pair.gex"
COLOR = "celltype"
BIN = Path(__file__).resolve().parents[3] / "modules/cellgeni/scanpy/plotembedding/resources/usr/bin"
PLOT = BIN / "scanpy_plotembedding.py"
PLOT_ARGS = ["--color", COLOR, "--dpi", "150", "--counts-key", "X", "--ncols", "2"]


def rows(path: Path) -> list:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def scores(table: Path) -> dict:
    """A scib table as {run: {metric: value}}, rounded to 3 digits; {} when the folder has none."""
    if not table.exists():
        return {}
    return {r["run"]: {k: round(float(v), 3) for k, v in r.items() if k != "run" and v != ""} for r in rows(table)}


def steps(folder: Path) -> dict:
    """Each run's embedding step (the last of its steps) from a folder's embeddings/embeddings.json."""
    listing = json.loads((folder / "embeddings" / "embeddings.json").read_text())
    found = {}
    for entry in listing["entries"]:
        summary = entry["steps"][-1]
        found[entry["name"]] = {
            "route": entry["route"],
            "steps": " → ".join(s["step"] for s in entry["steps"]),
            "n_dims": entry["n_dims"],
            "params": summary.get("params", {}),
            "device": summary.get("device") or "cpu",
            "gpu": summary.get("gpu"),
            "epochs": summary.get("epochs"),
            "skipped_steps": summary.get("skipped_steps"),
            "runtime_s": summary.get("runtime_s"),
            "versions": summary.get("versions", {}),
        }
    missing = [r for r in RUNS if r not in found]
    if missing:
        raise SystemExit(f"runs {', '.join(missing)} are not in {folder}/embeddings/embeddings.json")
    return found


def draw(dataset: dict, outdir: Path, target: Path) -> None:
    """The dataset's runs side by side, in the order of RUNS, from its folder's UMAP arrays."""
    import anndata as ad
    import numpy as np
    import pandas as pd

    folder = outdir / dataset["dir"]
    obs_names = pd.Index((folder / "obs_names.txt").read_text().split())
    with tempfile.TemporaryDirectory() as tmp:
        umaps = []
        for run in RUNS:
            umap = np.load(folder / "lowdim" / "umap" / f"{run}.npy")
            slim = ad.AnnData(obs=pd.DataFrame(index=obs_names), obsm={"X_umap": umap})
            umaps.append(f"{tmp}/{run}.h5ad")
            slim.write_h5ad(umaps[-1])
        env = dict(os.environ, PYTHONNOUSERSITE="1", NUMBA_CACHE_DIR=f"{tmp}/numba", MPLCONFIGDIR=f"{tmp}/mpl")
        subprocess.run([sys.executable, "-I", str(PLOT), "--adata", str(folder / f"{dataset['id']}.h5ad"),
                        "--coords", *umaps, "--names", *RUNS, "--basis", "umap", *PLOT_ARGS],
                       cwd=tmp, env=env, check=True)
        shutil.copyfile(Path(tmp) / "plots" / "umap" / f"{COLOR}.png", target)


def main(outdir: Path, docs: Path) -> None:
    datasets = {d["id"]: d for d in rows(outdir / "index" / "datasets.csv")}
    for wanted in (SAMPLE, POOLED):
        if wanted not in datasets:
            raise SystemExit(f"no {wanted} in {outdir}/index/datasets.csv")
    sample, pooled = datasets[SAMPLE], datasets[POOLED]
    assets = docs / "assets" / "bivi"
    assets.mkdir(parents=True, exist_ok=True)
    figure = assets / f"pbmc10k.{COLOR}.png"
    draw(sample, outdir, figure)

    folder = outdir / pooled["dir"]
    agreement = {r["run"]: {k: round(float(v), 3) for k, v in r.items() if k != "run"}
                 for r in rows(folder / "scib" / f"{POOLED}.knn_agreement.csv")}
    samples = {}
    for d in datasets.values():
        if d["id"] != POOLED and d["modality"] == "gex":
            samples[d["name"]] = {"n_obs": int(d["n_obs"]), "n_labels": int(d.get("n_labels") or 0),
                                  "scib": scores(outdir / d["dir"] / "scib" / f"{d['id']}.scib.csv")}
    numbers = {
        "runs": list(RUNS),
        "pbmc10k": {"n_obs": int(sample["n_obs"]), "figure": f"assets/bivi/{figure.name}",
                    "runs": steps(outdir / sample["dir"])},
        "pair": {"n_obs": int(pooled["n_obs"]), "n_batches": int(pooled["n_batches"]),
                 "n_labels": int(pooled.get("n_labels") or 0), "runs": steps(folder),
                 "scib": scores(folder / "scib" / f"{POOLED}.scib.csv"), "agreement": agreement},
        "samples": samples,
    }
    data = docs / "_data"
    data.mkdir(exist_ok=True)
    (data / "bivi.json").write_text(json.dumps(numbers, indent=2, sort_keys=True, ensure_ascii=False) + "\n")
    print(f"{len(RUNS)} runs: the figure in {figure}, numbers in {data / 'bivi.json'}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())  # the plot script runs in a temporary folder
