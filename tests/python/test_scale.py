"""Tests of the scale step's script (scanpy/scale): z-scores and robust scores, across all cells or within groups.
Run inside the scanpy image."""

import importlib.util
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location(
    "scanpy_scale", ROOT / "modules/cellgeni/scanpy/scale/resources/usr/bin/scanpy_scale.py")
scale = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(scale)


def write_dataset(path, n=200, seed=4):
    """Two groups whose genes differ in location and spread; gene 4 is mostly zeros (MAD 0), gene 5 constant. The
    rows are shuffled, so the groups interleave."""
    rng = np.random.default_rng(seed)
    x = rng.normal(size=(n, 6)) * [1, 2, 3, 0.5, 1, 0] + [0, 1, 2, 3, 0, 7]
    x[:, 4] = np.where(rng.random(n) < 0.8, 0, rng.exponential(2, n))
    group = np.array(["a"] * (n // 2) + ["b"] * (n - n // 2))
    x[group == "b", :4] = x[group == "b", :4] * 3 + 5
    order = rng.permutation(n)
    x, group = x[order].astype(np.float32), group[order]
    obs = pd.DataFrame({"batch": pd.Categorical(group)}, index=[f"cell{i}" for i in range(n)])
    ad.AnnData(X=x, obs=obs, var=pd.DataFrame(index=[f"g{j}" for j in range(6)])).write_h5ad(path)
    return x, group


def run(args):
    assert scale.main(args) == 0
    return ad.read_h5ad("out.scale.h5ad"), json.loads(Path("out.scale.json").read_text())


def zscores(x):
    sd = x.std(axis=0, ddof=1)
    return (x - x.mean(axis=0)) / np.where(sd > 0, sd, 1)


def test_zscore_within_groups(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    x, group = write_dataset("data.h5ad")
    out, summary = run(["--adata", "data.h5ad", "--prefix", "out", "--method", "zscore", "--by", "batch",
                        "--max-value", "2.5"])
    expected = np.empty_like(x)
    for g in ("a", "b"):
        expected[group == g] = zscores(x[group == g])
    np.testing.assert_allclose(out.X, np.clip(expected, -2.5, 2.5), atol=1e-5)
    assert out.X.dtype == np.float32 and list(out.obs_names) == [f"cell{i}" for i in range(len(x))]
    assert summary["n_groups"] == 2 and summary["groups"]["a"]["constant"] == 1 and summary["finite"]


def test_zscore_across_all_cells(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    x, _ = write_dataset("data.h5ad")
    out, summary = run(["--adata", "data.h5ad", "--prefix", "out", "--method", "zscore"])
    np.testing.assert_allclose(out.X, zscores(x), atol=1e-5)
    assert summary["n_groups"] == 1 and summary["by"] is None


def test_robust_within_groups(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    x, group = write_dataset("data.h5ad")
    out, summary = run(["--adata", "data.h5ad", "--prefix", "out", "--method", "robust", "--by", "batch",
                        "--max-value", "10"])
    for g in ("a", "b"):
        block, got = x[group == g].astype(np.float64), out.X[group == g]
        median = np.median(block, axis=0)
        mad = 1.4826 * np.median(np.abs(block - median), axis=0)
        np.testing.assert_allclose(got[:, :4], np.clip((block[:, :4] - median[:4]) / mad[:4], -10, 10), atol=1e-4)
        # gene 4: MAD 0 (mostly zeros), so its standard deviation divides it; gene 5: constant, so 0
        assert mad[4] == 0
        np.testing.assert_allclose(got[:, 4], np.clip(block[:, 4] / block[:, 4].std(ddof=1), -10, 10), atol=1e-4)
        assert np.all(got[:, 5] == 0)
        assert summary["groups"][g] == {"n_obs": int((group == g).sum()), "constant": 1, "sd_fallback": 2}


def test_group_of_one_cell_is_refused(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    write_dataset("data.h5ad")
    data = ad.read_h5ad("data.h5ad")
    data.obs["batch"] = data.obs["batch"].cat.add_categories("c")
    data.obs.iloc[0, 0] = "c"
    data.write_h5ad("data.h5ad")
    with pytest.raises(SystemExit, match="fewer than 2 cells"):
        scale.main(["--adata", "data.h5ad", "--prefix", "out", "--method", "zscore", "--by", "batch"])


def test_missing_column_is_refused(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    write_dataset("data.h5ad")
    with pytest.raises(SystemExit, match="no obs column donor"):
        scale.main(["--adata", "data.h5ad", "--prefix", "out", "--method", "robust", "--by", "donor"])
