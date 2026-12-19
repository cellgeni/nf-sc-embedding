"""Tests of the batch integration scripts (residual regression, Harmony), the kNN agreement and the report. The
regression, agreement and report tests run in the scanpy image, the Harmony ones in the harmonypy image (-k harmony),
and the GPU ones (-k gpu) in the rapids-singlecell image on a GPU node."""

import importlib.util
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[2]
SCANPY = importlib.util.find_spec("scanpy") is not None
HARMONYPY = importlib.util.find_spec("harmonypy") is not None
GPU = importlib.util.find_spec("rapids_singlecell") is not None


def load(module_path, name):
    spec = importlib.util.spec_from_file_location(name, ROOT / module_path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


regress = load("modules/cellgeni/scanpy/regressout/resources/usr/bin/scanpy_regressout.py", "scanpy_regressout")
gpu_regress = load("modules/cellgeni/rapidssinglecell/regressout/resources/usr/bin/rapidssinglecell_regressout.py",
                   "rapidssinglecell_regressout")
harmony = load("modules/cellgeni/harmonypy/harmony/resources/usr/bin/harmonypy_harmony.py", "harmonypy_harmony")
gpu_harmony = load("modules/cellgeni/rapidssinglecell/harmony/resources/usr/bin/rapidssinglecell_harmony.py",
                   "rapidssinglecell_harmony")
agreement = load("modules/cellgeni/anndata/knnagreement/resources/usr/bin/anndata_knnagreement.py",
                 "anndata_knnagreement")
report = load("modules/cellgeni/report/html/resources/usr/bin/report_html.py", "report_html")


def write_counts(path, n=300, genes=40, seed=0):
    """Counts whose genes all scale with each cell's depth, and a categorical batch."""
    rng = np.random.default_rng(seed)
    depth = rng.integers(500, 5000, n)
    profile = rng.dirichlet(np.ones(genes))
    counts = rng.poisson(np.outer(depth, profile)).astype(np.int32)
    obs = pd.DataFrame({"batch": pd.Categorical(rng.choice(["b1", "b2"], n)), "score": rng.normal(size=n)},
                       index=[f"cell{i}" for i in range(n)])
    ad.AnnData(X=sp.csr_matrix(counts), obs=obs, var=pd.DataFrame(index=[f"g{j}" for j in range(genes)])).write_h5ad(path)
    return counts, obs


def write_normalized(path, counts, names):
    """log1p of the counts normalised to 1e4 per cell, with no obs columns (as scanpy/log1pnorm writes)."""
    values = np.log1p(counts / counts.sum(axis=1, keepdims=True) * 1e4).astype(np.float32)
    ad.AnnData(X=sp.csr_matrix(values), obs=pd.DataFrame(index=names),
               var=pd.DataFrame(index=[f"g{j}" for j in range(counts.shape[1])])).write_h5ad(path)
    return values


@pytest.mark.skipif(not SCANPY, reason="needs the scanpy image")
def test_regression_leaves_residuals_uncorrelated_with_the_computed_depth(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    counts, obs = write_counts("counts.h5ad")
    write_normalized("normalized.h5ad", counts, obs.index)
    # the normalised object's cells in another order: covariates are matched by name
    shuffled = ad.read_h5ad("normalized.h5ad")
    shuffled = shuffled[np.random.default_rng(1).permutation(shuffled.n_obs)].copy()
    shuffled.write_h5ad("shuffled.h5ad")
    assert regress.main(["--adata", "counts.h5ad", "--matrix", "shuffled.h5ad", "--keys", "total_counts, score",
                         "--prefix", "r"]) == 0
    out = ad.read_h5ad("r.regress.h5ad")
    assert list(out.obs_names) == list(shuffled.obs_names)
    assert isinstance(out.X, np.ndarray) and out.X.dtype == np.float32
    depth = counts.sum(axis=1)[[int(c[4:]) for c in out.obs_names]]
    for j in range(out.n_vars):
        assert abs(np.corrcoef(out.X[:, j], depth)[0, 1]) < 1e-3
    import json

    summary = json.load(open("r.regress.json"))
    assert summary["keys"] == ["total_counts", "score"] and summary["computed"] == ["total_counts"]


@pytest.mark.skipif(not SCANPY, reason="needs the scanpy image")
def test_regression_refuses_mixed_or_missing_covariates(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    counts, obs = write_counts("counts.h5ad")
    with pytest.raises(SystemExit, match="not numeric"):
        regress.main(["--adata", "counts.h5ad", "--keys", "batch,score", "--prefix", "r"])
    with pytest.raises(SystemExit, match="no obs column pct_mito"):
        regress.main(["--adata", "counts.h5ad", "--keys", "pct_mito", "--prefix", "r"])
    # one categorical covariate alone regresses out its categories' means
    assert regress.main(["--adata", "counts.h5ad", "--keys", "batch", "--prefix", "r"]) == 0
    out = ad.read_h5ad("r.regress.h5ad")
    means = pd.DataFrame(out.X).groupby(obs["batch"].to_numpy(), observed=True).mean()
    assert np.allclose(means.iloc[0], means.iloc[1], atol=1e-3)


@pytest.mark.skipif(not GPU, reason="needs the rapids-singlecell image and a GPU")
def test_gpu_regression_equals_cpu_regression(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    counts, obs = write_counts("counts.h5ad", n=2000, genes=60)
    write_normalized("normalized.h5ad", counts, obs.index)
    for module, prefix in ((regress, "cpu"), (gpu_regress, "gpu")):
        assert module.main(["--adata", "counts.h5ad", "--matrix", "normalized.h5ad",
                            "--keys", "total_counts,n_genes_by_counts", "--prefix", prefix]) == 0
    cpu, gpu = ad.read_h5ad("cpu.regress.h5ad"), ad.read_h5ad("gpu.regress.h5ad")
    assert np.allclose(cpu.X, gpu.X, atol=1e-3)


def write_batched_embedding(path, n=600, dims=10, seed=0):
    """Three cell types in two batches, the second batch shifted: an embedding Harmony should mix."""
    rng = np.random.default_rng(seed)
    types = rng.integers(0, 3, n)
    batch = rng.choice(["b1", "b2"], n)
    centres = rng.normal(scale=6, size=(3, dims))
    shift = np.where(batch == "b2", 4.0, 0.0)[:, None] * np.eye(dims)[0]
    values = (centres[types] + rng.normal(size=(n, dims)) + shift).astype(np.float32)
    obs = pd.DataFrame({"batch": pd.Categorical(batch), "type": pd.Categorical(types.astype(str))},
                       index=[f"cell{i}" for i in range(n)])
    ad.AnnData(obs=obs, obsm={"X_pca": values}).write_h5ad(path)
    return values, obs


def batch_mixing(values, batch, k=15):
    """Mean fraction of each cell's k nearest neighbours from the other batch (exact, with NumPy only: the harmonypy
    image has no scikit-learn)."""
    values = np.asarray(values, dtype=np.float64)
    squared = (values ** 2).sum(axis=1)
    distances = squared[:, None] + squared[None, :] - 2 * values @ values.T
    np.fill_diagonal(distances, np.inf)
    index = np.argpartition(distances, k, axis=1)[:, :k]
    return float((batch[index] != batch[:, None]).mean())


@pytest.mark.skipif(not HARMONYPY, reason="needs the harmonypy image")
def test_harmony_mixes_the_batches_and_keeps_the_cell_order(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    values, obs = write_batched_embedding("embedding.h5ad")
    obs.iloc[::-1].pipe(lambda o: ad.AnnData(obs=o)).write_h5ad("dataset.h5ad")  # obs in another order
    assert harmony.main(["--adata", "dataset.h5ad", "--embedding", "embedding.h5ad", "--key", "X_pca",
                         "--batch-key", "batch", "--prefix", "h"]) == 0
    out = ad.read_h5ad("h.harmony.h5ad")
    assert list(out.obs_names) == list(obs.index)
    corrected = out.obsm["X_harmony"]
    assert corrected.shape == values.shape and np.isfinite(corrected).all()
    batch = obs["batch"].to_numpy()
    assert batch_mixing(corrected, batch) > batch_mixing(values, batch) + 0.1


@pytest.mark.skipif(not HARMONYPY, reason="needs the harmonypy image")
def test_harmony_refuses_one_batch_or_missing_values(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    write_batched_embedding("embedding.h5ad")
    adata = ad.read_h5ad("embedding.h5ad")
    adata.obs["one"] = "b1"
    adata.obs["holes"] = adata.obs["batch"].astype(object).where(np.arange(adata.n_obs) % 7 > 0)
    adata.write_h5ad("embedding.h5ad")
    with pytest.raises(SystemExit, match="one batch"):
        harmony.main(["--adata", "embedding.h5ad", "--embedding", "embedding.h5ad", "--batch-key", "one",
                      "--prefix", "h"])
    with pytest.raises(SystemExit, match="have no value"):
        harmony.main(["--adata", "embedding.h5ad", "--embedding", "embedding.h5ad", "--batch-key", "holes",
                      "--prefix", "h"])
    with pytest.raises(SystemExit, match="no obs column"):
        harmony.main(["--adata", "embedding.h5ad", "--embedding", "embedding.h5ad", "--batch-key", "sample",
                      "--prefix", "h"])


@pytest.mark.skipif(not GPU, reason="needs the rapids-singlecell image and a GPU")
def test_gpu_harmony_mixes_the_batches(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    values, obs = write_batched_embedding("embedding.h5ad", n=3000)
    assert gpu_harmony.main(["--adata", "embedding.h5ad", "--embedding", "embedding.h5ad", "--key", "X_pca",
                             "--batch-key", "batch", "--prefix", "h"]) == 0
    corrected = ad.read_h5ad("h.harmony.h5ad").obsm["X_harmony"]
    assert corrected.shape == values.shape and np.isfinite(corrected).all()
    batch = obs["batch"].to_numpy()
    assert batch_mixing(corrected, batch) > batch_mixing(values, batch) + 0.1


def write_graph(path, neighbours, names):
    """A slim object whose obsp['distances'] has the given neighbours per cell (distance 1)."""
    n = len(names)
    rows = np.repeat(np.arange(n), [len(x) for x in neighbours])
    cols = np.concatenate(neighbours)
    distances = sp.csr_matrix((np.ones(len(cols), dtype=np.float32), (rows, cols)), shape=(n, n))
    ad.AnnData(obs=pd.DataFrame(index=names), obsp={"distances": distances,
                                                    "connectivities": distances.copy()}).write_h5ad(path)


@pytest.mark.skipif(not SCANPY, reason="needs the scanpy image")
def test_knn_agreement_counts_shared_neighbours_by_cell_name(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    names = ["a", "b", "c", "d"]
    write_graph("one.h5ad", [[1, 2], [0, 2], [0, 1], [0, 1]], names)
    write_graph("same.h5ad", [[1, 2], [0, 2], [0, 1], [0, 1]], names)
    # half of each cell's neighbours in common, with the cells in another order
    order = [3, 2, 1, 0]
    other = [[1, 3], [0, 3], [0, 1], [0, 2]]  # a: b, d; b: a, d; c: a, b; d: a, c
    position = {names[i]: k for k, i in enumerate(order)}
    write_graph("other.h5ad", [[position[names[j]] for j in other[i]] for i in order], [names[i] for i in order])
    assert agreement.main(["--graphs", "one.h5ad", "same.h5ad", "other.h5ad", "--names", "z_one", "same", "other",
                           "--prefix", "u"]) == 0
    table = pd.read_csv("u.knn_agreement.csv", index_col="run")
    assert list(table.index) == list(table.columns) == ["other", "same", "z_one"]
    assert table.loc["same", "z_one"] == 1.0
    # a shares b (of b, c), b shares a, c shares both, d shares a (of a, b): (0.5 + 0.5 + 1 + 0.5) / 4
    assert table.loc["other", "z_one"] == pytest.approx(0.625)
    assert Path("u.knn_agreement.svg").read_text().lstrip().startswith(("<?xml", "<svg"))


@pytest.mark.skipif(not SCANPY, reason="needs the scanpy image")
def test_report_embeds_every_figure_and_table(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    for folder in ("f1", "f2"):
        Path(folder).mkdir()
        Path(folder, "celltype.png").write_bytes(b"\x89PNG\r\n\x1a\nfake")
    Path("scib.csv").write_text("run,Total,Bio conservation\npca,0.61234,0.7\n")
    Path("scib.svg").write_text("<?xml version='1.0'?>\n<svg xmlns='http://www.w3.org/2000/svg'><rect/></svg>")
    Path("manifest.tsv").write_text("atlas.gex\tatlas/gex\tunit\tatlas.gex\t-1\n"
                                    "atlas.gex\tatlas/gex\tumap_figure\tcelltype\t0\n"
                                    "atlas.gex\tatlas/gex\tscib_table\tscib\t2\n"
                                    "atlas.gex\tatlas/gex\tscib_figure\tscib\t3\n"
                                    "S1.gex\tsamples/S1\tunit\tS1.gex\t-1\n"
                                    "S1.gex\tsamples/S1\ttsne_figure\tcelltype\t1\n")
    Path("runs.csv").write_text('run,route,regress\npca,gex:pca,"total_counts,score"\n')
    assert report.main(["--manifest", "manifest.tsv", "--files", "f1/celltype.png", "f2/celltype.png", "scib.csv",
                        "scib.svg", "--runs", "runs.csv", "--version", "0.2.0", "--prefix", "report"]) == 0
    page = Path("report.html").read_text()
    assert page.count("data:image/png;base64,") == 2
    assert "<svg" in page and "0.612" in page and "total_counts,score" in page
    assert page.index("atlas/gex") < page.index("samples/S1")
    s1 = page.index("samples/S1", page.index("</nav>"))  # S1's section, after the table of contents
    assert page.index("<h3>UMAPs</h3>") < s1 < page.index("<h3>t-SNEs</h3>")
