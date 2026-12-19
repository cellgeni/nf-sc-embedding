"""Tests of the dense normalisations' scripts: Pearson residuals (scanpy/pearsonresiduals) and PFlog (scanpy/pflog),
against scanpy's own functions on the whole matrix. Run inside the scanpy image (Pearson residuals) and the scanpy 1.13
image (both): the PFlog tests skip where scanpy has no pp.normalize_shifted_clr."""

import importlib.util
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scanpy as sc
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / "modules/cellgeni/scanpy"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


pearson = load("scanpy_pearsonresiduals", SCRIPTS / "pearsonresiduals/resources/usr/bin/scanpy_pearsonresiduals.py")
pflog = load("scanpy_pflog", SCRIPTS / "pflog/resources/usr/bin/scanpy_pflog.py")
needs_pflog = pytest.mark.skipif(not hasattr(sc.pp, "normalize_shifted_clr"),
                                 reason="scanpy < 1.13 has no pp.normalize_shifted_clr")
# scanpy warns about the test data's cell without counts, which the scripts handle as scanpy does
pytestmark = pytest.mark.filterwarnings("ignore:Some cells have zero counts")


def pearson_reference(x, **kwargs):
    """scanpy's residuals of the whole matrix: `out=True` from 1.13, `inplace=False` before."""
    import inspect

    function = sc.experimental.pp.normalize_pearson_residuals
    data = ad.AnnData(x.astype(np.float64))
    if "out" in inspect.signature(function).parameters:
        return function(data, out=True, **kwargs)
    return function(data, inplace=False, **kwargs)["X"]


def write_counts(path, n=300, genes=80, seed=4, layer=False):
    """Negative binomial counts with gene means over three orders of magnitude; gene 0 and cell 0 have no counts."""
    rng = np.random.default_rng(seed)
    means = np.exp(rng.uniform(-3, 4, genes)) * rng.uniform(0.5, 2, (n, 1))
    x = rng.negative_binomial(5, 5 / (5 + means)).astype(np.float32)
    x[:, 0] = 0
    x[0] = 0
    obs = pd.DataFrame(index=[f"cell{i}" for i in range(n)])
    var = pd.DataFrame(index=[f"g{j}" for j in range(genes)])
    data = ad.AnnData(X=sp.csr_matrix(x), obs=obs, var=var)
    if layer:
        data.layers["counts"] = data.X.copy()
        data.X = sp.csr_matrix(np.log1p(x))
    data.write_h5ad(path)
    return x


def write_mask(path, genes, picked):
    selected = np.zeros(genes, dtype=bool)
    selected[picked] = True
    var = pd.DataFrame({"selected": selected, "score": np.arange(genes, dtype=float)},
                       index=[f"g{j}" for j in range(genes)])
    ad.AnnData(obs=pd.DataFrame(index=pd.Index([], dtype=str)), var=var).write_h5ad(path)
    return np.flatnonzero(selected)


def run(module, step, args):
    assert module.main(args) == 0
    return ad.read_h5ad(f"out.{step}.h5ad"), json.loads(Path(f"out.{step}.json").read_text())


def test_pearson_every_gene(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    x = write_counts("data.h5ad")
    out, summary = run(pearson, "pearson_residuals", ["--adata", "data.h5ad", "--prefix", "out"])
    expected = pearson_reference(x)
    np.testing.assert_allclose(out.X, expected, rtol=1e-5, atol=1e-5)
    assert out.X.dtype == np.float32 and isinstance(out.X, np.ndarray)
    assert np.all(out.X[:, 0] == 0) and np.all(out.X[0] == 0)
    assert summary["clip_used"] == pytest.approx(np.sqrt(300)) and summary["n_vars"] == 80


def test_pearson_selected_genes_keep_every_gene_totals(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    x = write_counts("data.h5ad", layer=True)
    picked = write_mask("mask.h5ad", 80, [3, 7, 20, 41, 60])
    out, summary = run(pearson, "pearson_residuals", ["--adata", "data.h5ad", "--prefix", "out", "--counts-key",
                                                      "layers/counts", "--selected", "mask.h5ad", "--theta", "10",
                                                      "--clip", "4"])
    whole = pearson_reference(x, theta=10, clip=4)
    np.testing.assert_allclose(out.X, whole[:, picked], rtol=1e-5, atol=1e-5)
    assert list(out.var_names) == [f"g{j}" for j in picked] and "score" in out.var and "selected" not in out.var
    assert summary["params"] == {"counts_key": "layers/counts", "theta": 10.0, "clip": 4.0, "selected": True}


def test_pearson_refuses_normalised_values(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    write_counts("data.h5ad", layer=True)
    with pytest.raises(SystemExit, match="not whole numbers"):
        pearson.main(["--adata", "data.h5ad", "--prefix", "out"])


@needs_pflog
def test_pflog_every_gene(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    x = write_counts("data.h5ad")
    out, summary = run(pflog, "pflog", ["--adata", "data.h5ad", "--prefix", "out"])
    reference = ad.AnnData(x.astype(np.float64))
    expected = sc.pp.normalize_shifted_clr(reference, out=True)
    np.testing.assert_allclose(out.X, expected, rtol=1e-5, atol=1e-5)
    assert out.X.dtype == np.float32 and isinstance(out.X, np.ndarray)
    assert np.all(out.X[0] == 0) and summary["n_obs_without_counts"] == 1
    np.testing.assert_allclose(out.X.sum(axis=1), 0, atol=1e-3)


@needs_pflog
def test_pflog_selected_genes_centred_over_every_gene(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    x = write_counts("data.h5ad", layer=True)
    picked = write_mask("mask.h5ad", 80, [3, 7, 20, 41, 60])
    out, summary = run(pflog, "pflog", ["--adata", "data.h5ad", "--prefix", "out", "--counts-key", "layers/counts",
                                        "--selected", "mask.h5ad", "--alpha", "0.3"])
    whole = sc.pp.normalize_shifted_clr(ad.AnnData(x.astype(np.float64)), alpha=0.3, out=True)
    np.testing.assert_allclose(out.X, whole[:, picked], rtol=1e-5, atol=1e-5)
    assert summary["alpha_used"] == 0.3 and summary["params"]["alpha"] == 0.3


def test_pflog_estimate_matches_the_closed_form(tmp_path, monkeypatch):
    """scanpy's estimate (1.13): alpha = sum (var - mu) mu^2 / sum mu^4, population variances."""
    monkeypatch.chdir(tmp_path)
    x = write_counts("data.h5ad").astype(np.float64)
    mu, var = x.mean(axis=0), x.var(axis=0)
    expected = np.sum((var - mu) * mu**2) / np.sum(mu**4)
    _, summary = run(pflog, "pflog", ["--adata", "data.h5ad", "--prefix", "out"])
    assert summary["alpha_used"] == pytest.approx(expected, rel=1e-9) and expected > 0


def test_pflog_refuses_underdispersed_counts(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    x = np.tile(np.array([[1, 2, 3, 4]], dtype=np.float32), (50, 1))  # no variance at all: alpha < 0
    ad.AnnData(X=sp.csr_matrix(x), obs=pd.DataFrame(index=[f"c{i}" for i in range(50)]),
               var=pd.DataFrame(index=list("abcd"))).write_h5ad("data.h5ad")
    with pytest.raises(SystemExit, match="underdispersed"):
        pflog.main(["--adata", "data.h5ad", "--prefix", "out"])


hvg = load("scanpy_hvg", SCRIPTS / "hvg/resources/usr/bin/scanpy_hvg.py")


def test_hvg_pearson_residuals_flavour(tmp_path, monkeypatch):
    """The HVG script's pearson_residuals flavour selects scanpy's genes, among those with counts."""
    monkeypatch.chdir(tmp_path)
    x = write_counts("data.h5ad")
    assert hvg.main(["--adata", "data.h5ad", "--prefix", "out", "--flavor", "pearson_residuals", "--n-top-genes",
                     "20"]) == 0
    mask = ad.read_h5ad("out.hvg.h5ad").var
    reference = ad.AnnData(x[:, 1:], var=pd.DataFrame(index=[f"g{j}" for j in range(1, 80)]))
    sc.experimental.pp.highly_variable_genes(reference, flavor="pearson_residuals", n_top_genes=20)
    assert set(mask.index[mask["selected"]]) == set(reference.var_names[reference.var["highly_variable"]])
    assert mask["selected"].sum() == 20 and not mask.loc["g0", "selected"]
