"""Tests of the BANKSY script against pybanksy itself. Run inside the pybanksy image (pytest installed on the fly):

    python -m pytest tests/python/test_pybanksy.py -q
"""

import contextlib
import importlib.util
import io
import json
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("banksy", reason="needs the pybanksy image")
import anndata as ad  # noqa: E402
import pandas as pd  # noqa: E402
from banksy.initialize_banksy import initialize_banksy  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location(
    "banksy_script", ROOT / "modules/cellgeni/pybanksy/banksy/resources/usr/bin/pybanksy_banksy.py")
script = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(script)


def slices(n_per_slice=(150, 120)):
    """Two slices in the same coordinate frame (both on [0, 100)^2), each in two domains across x, the second slice's
    in the reverse order. A cell's expression is its type's (two types, 10 genes each); the domains differ only in
    their mix of types (80:20 and 20:80), which only a cell's neighbours show."""
    rng = np.random.default_rng(5)
    coordinates, names, domains = [], [], []
    for i, n in enumerate(n_per_slice):
        xy = rng.uniform(0, 100, size=(n, 2))
        domain = (xy[:, 0] >= 50).astype(int)
        coordinates.append(xy)
        names += [f"S{i}"] * n
        domains.append(domain if i == 0 else 1 - domain)
    coordinates, domains = np.vstack(coordinates), np.concatenate(domains)
    types = (rng.random(len(names)) < np.where(domains == 0, 0.2, 0.8)).astype(int)
    expression = rng.gamma(1.0, 1.0, size=(len(names), 40))
    expression[:, :10] += 3 * (types == 0)[:, None]
    expression[:, 10:20] += 3 * (types == 1)[:, None]
    return coordinates, np.array(names, dtype=object), np.log1p(expression), domains, types


def weights(coordinates, k_geom=6, max_m=1):
    adata = ad.AnnData(X=np.zeros((len(coordinates), 1)))
    adata.obsm["coord_xy"] = coordinates
    adata.obs["x"], adata.obs["y"] = coordinates[:, 0], coordinates[:, 1]
    with contextlib.redirect_stdout(io.StringIO()):
        banksy = initialize_banksy(adata, ("x", "y", "coord_xy"), num_neighbours=k_geom, max_m=max_m,
                                   plt_edge_hist=False, plt_nbr_weights=False, plt_agf_angles=False, plt_theta=False)
    return banksy["scaled_gaussian"]["weights"]


def test_apart_gives_each_slice_its_own_graph():
    """pybanksy on the moved coordinates of both slices gives, for each slice, exactly the weights it gives that
    slice alone: no neighbour crosses slices."""
    coordinates, names, _, _, _ = slices()
    pooled = weights(script.apart(coordinates, names))
    for name in ("S0", "S1"):
        rows = np.flatnonzero(names == name)
        alone = weights(coordinates[rows])
        for m in pooled:
            block = pooled[m][rows][:, rows]
            assert block.nnz == pooled[m][rows].nnz
            np.testing.assert_allclose(block.toarray(), alone[m].toarray(), atol=1e-12)


def test_unmoved_slices_share_neighbours():
    """The check the moving guards against: both slices in one frame, as given, share neighbours."""
    coordinates, names, _, _, _ = slices()
    graph = weights(coordinates)[0]
    rows = np.repeat(np.arange(graph.shape[0]), np.diff(graph.indptr))
    assert (names[graph.indices] != names[rows]).any()


@pytest.fixture
def inputs(tmp_path):
    coordinates, names, expression, domains, types = slices()
    obs = pd.DataFrame({"sample": names}, index=[f"c{i}" for i in range(len(names))])
    counts = ad.AnnData(X=np.zeros_like(expression), obs=obs, obsm={"spatial": coordinates})
    counts.write_h5ad(tmp_path / "counts.h5ad")
    # the matrix object's cells in another order: the script aligns by name
    order = np.random.default_rng(0).permutation(len(names))
    ad.AnnData(X=expression[order], obs=obs.iloc[order][[]]).write_h5ad(tmp_path / "norm.h5ad")
    return tmp_path, pd.DataFrame({"domain": domains, "type": types}, index=obs.index)


def run(tmp_path, prefix, *extra):
    script.main(["--adata", str(tmp_path / "norm.h5ad"), "--coordinates", str(tmp_path / "counts.h5ad"),
                 "--prefix", str(tmp_path / prefix), "--k-geom", "6", "--n-comps", "5", *extra])
    summary = json.loads((tmp_path / f"{prefix}.banksy.json").read_text())
    embedding = ad.read_h5ad(tmp_path / f"{prefix}.banksy.h5ad")
    return summary, embedding


def test_script(inputs):
    tmp_path, _ = inputs
    summary, embedding = run(tmp_path, "t", "--slice-key", "sample")
    assert summary["n_slices"] == 2
    assert summary["cross_slice_neighbours"] == 0
    assert summary["n_banksy_features"] == 3 * 40
    assert embedding.obsm["X_banksy"].shape == (270, 5)
    assert np.isfinite(embedding.obsm["X_banksy"]).all()


def test_missing_slice_column_is_one_slice(inputs):
    tmp_path, _ = inputs
    summary, _ = run(tmp_path, "t", "--slice-key", "region")
    assert summary["n_slices"] == 1
    assert summary["params"]["slice_key"] is None


def test_neighbourhood_share_separates_domains(inputs):
    """Cells of one type in different domains are further apart with the neighbourhood's share at 0.8 than with none:
    the domains differ only in their mix of types, which BANKSY sees through each cell's neighbours."""
    tmp_path, cells = inputs

    def separation(embedding):
        x = embedding.obsm["X_banksy"].astype(np.float64)
        known = cells.reindex(embedding.obs_names)
        ratios = []
        for t in (0, 1):
            of_type = (known["type"] == t).to_numpy()
            d = known["domain"].to_numpy()[of_type]
            y = x[of_type]
            centres = np.array([y[d == k].mean(axis=0) for k in (0, 1)])
            spread = np.mean([np.linalg.norm(y[d == k] - centres[k], axis=1).mean() for k in (0, 1)])
            ratios.append(np.linalg.norm(centres[0] - centres[1]) / spread)
        return float(np.mean(ratios))

    _, alone = run(tmp_path, "own", "--slice-key", "sample", "--lambda", "0")
    _, banksy = run(tmp_path, "nbr", "--slice-key", "sample", "--lambda", "0.8")
    assert separation(banksy) > separation(alone)


def test_lambda_out_of_range(inputs):
    tmp_path, _ = inputs
    with pytest.raises(SystemExit, match="between 0 and 1"):
        run(tmp_path, "t", "--lambda", "1.5")
