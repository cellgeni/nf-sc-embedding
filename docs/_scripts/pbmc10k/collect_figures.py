"""Copy the PBMC10K run's figures and numbers into the documentation site.

    python3 collect_figures.py <outdir> <docs>

For every run in <outdir>/index/embeddings.csv: its UMAP coloured by cell type (plots/umap/celltype/<run>.png) goes to
<docs>/assets/pbmc10k/<modality>.<run>.png. The runs on each modality's own cells are taken when the run has them
(--multiome_mode independent or all), else those on the shared cells (shared, the default). Each modality's runs side
by side go to <docs>/assets/pbmc10k/<modality>.compare.png: a folder's plots/umap/celltype.png when the folder holds one
modality, else drawn by the pipeline's own plot script (SCANPY_PLOTEMBEDDING's, with VISUALISE's arguments) from the
folder's lowdim/umap/<run>.npy, since a shared folder's figure has the runs of both. Runs of a multiome route (WNN, MOFA+,
joint spectral) sit in the shared folder under the gex dataset; they are keyed as modality "multiome", and their
comparison figure also has the two runs they read (gex_run, atac_run). The embedding step's numbers (route, step,
components, parameters, device, runtime, versions) go to <docs>/_data/pbmc10k.json, keyed by modality and run, which
the method pages read as site.data.pbmc10k.<modality>.<run>.
"""

import csv
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

COLOR = "celltype"
BIN = Path(__file__).resolve().parents[3] / "modules/cellgeni/scanpy/plotembedding/resources/usr/bin"
PLOT = BIN / "scanpy_plotembedding.py"
PLOT_ARGS = ["--color", COLOR, "--dpi", "150", "--counts-key", "X"]  # VISUALISE's, with the config's plot_color_by


def draw_compare(rows: list, outdir: Path, target: Path) -> None:
    """One modality's runs side by side, from their folder's UMAP arrays, with the pipeline's plot script."""
    import anndata as ad
    import numpy as np
    import pandas as pd

    folder = outdir / rows[0]["dir"]
    obs_names = pd.Index((folder / "obs_names.txt").read_text().split())
    rows = sorted(rows, key=lambda r: r["run"])  # VISUALISE sorts a folder's runs by name
    with tempfile.TemporaryDirectory() as tmp:
        umaps = []
        for row in rows:
            umap = np.load(folder / "lowdim" / "umap" / f"{row['run']}.npy")
            slim = ad.AnnData(obs=pd.DataFrame(index=obs_names), obsm={"X_umap": umap})
            umaps.append(f"{tmp}/{row['run']}.h5ad")
            slim.write_h5ad(umaps[-1])
        env = dict(os.environ, PYTHONNOUSERSITE="1", NUMBA_CACHE_DIR=f"{tmp}/numba", MPLCONFIGDIR=f"{tmp}/mpl")
        subprocess.run([sys.executable, "-I", str(PLOT), "--adata", str(folder / f"{rows[0]['dataset']}.h5ad"),
                        "--coords", *umaps, "--names", *[r["run"] for r in rows], "--basis", "umap", *PLOT_ARGS],
                       cwd=tmp, env=env, check=True)
        shutil.copyfile(Path(tmp) / "plots" / "umap" / f"{COLOR}.png", target)


def params_of(row: dict) -> dict:
    """index/embeddings.csv's params column: key=value pairs joined by ';'."""
    return dict(pair.split("=", 1) for pair in row.get("params", "").split(";") if "=" in pair)


def main(outdir: Path, docs: Path) -> None:
    assets = docs / "assets" / "pbmc10k"
    assets.mkdir(parents=True, exist_ok=True)
    with open(outdir / "index" / "embeddings.csv", newline="") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise SystemExit(f"no runs in {outdir}/index/embeddings.csv")
    own = [r for r in rows if ".shared." not in r["dataset"]]
    rows = own or rows
    for row in rows:
        if row["route"].startswith("multiome:"):
            row["modality"] = "multiome"
    modalities = {}
    for row in rows:
        modalities.setdefault(row["dir"], set()).add(row["modality"])
    for modality in sorted({r["modality"] for r in rows}):
        runs = [r for r in rows if r["modality"] == modality]
        if modality == "multiome":
            inputs = {v for r in runs for k, v in params_of(r).items() if k in ("gex_run", "atac_run")}
            runs = runs + [r for r in rows if r["run"] in inputs and r["dir"] == runs[0]["dir"]]
        folder = runs[0]["dir"]
        target = assets / f"{modality}.compare.png"
        if len(runs) < 2:
            continue
        if len(modalities[folder]) == 1:
            shutil.copyfile(outdir / folder / "plots" / "umap" / f"{COLOR}.png", target)
        else:
            draw_compare(runs, outdir, target)

    numbers: dict = {}
    for row in sorted(rows, key=lambda r: (r["modality"], r["run"])):
        folder = outdir / row["dir"]
        listing = json.loads((folder / "embeddings" / "embeddings.json").read_text())
        entry = next((e for e in listing["entries"] if e["name"] == row["run"]), None)
        if entry is None:
            raise SystemExit(f"run {row['run']} is not in {folder}/embeddings/embeddings.json")
        summary = entry["steps"][-1]  # the embedding step; the steps before it select and normalise
        figure = folder / "plots" / "umap" / COLOR / f"{row['run']}.png"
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

    data = docs / "_data"
    data.mkdir(exist_ok=True)
    (data / "pbmc10k.json").write_text(json.dumps(numbers, indent=2, sort_keys=True) + "\n")
    runs = sum(len(v) for v in numbers.values())
    print(f"{runs} runs: figures in {assets}, numbers in {data / 'pbmc10k.json'}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    main(Path(sys.argv[1]), Path(sys.argv[2]))
