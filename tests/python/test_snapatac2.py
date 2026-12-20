"""Tests of the spectral script's CPU path against snapATAC2 itself, and of the feature selection's ranking. Run inside
the snapatac2 image (pytest installed on the fly):

    python -m pytest tests/python/test_snapatac2.py -q
"""

import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest
import scipy.sparse as sp

snap = pytest.importorskip("snapatac2", reason="needs the snapatac2 image")
import anndata as ad  # noqa: E402
import pandas as pd  # noqa: E402
from snapatac2.preprocessing import _basic  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location(
    "spectral", ROOT / "modules/cellgeni/snapatac2/spectral/resources/usr/bin/snapatac2_spectral.py")
spectral = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(spectral)
SELECT_SPEC = importlib.util.spec_from_file_location(
    "selectfeatures", ROOT / "modules/cellgeni/snapatac2/selectfeatures/resources/usr/bin/snapatac2_selectfeatures.py")
selectfeatures = importlib.util.module_from_spec(SELECT_SPEC)
SELECT_SPEC.loader.exec_module(selectfeatures)
UPSTREAM_RANKING = _basic._find_most_accessible_features  # before the selection script replaces it


def clustered(empty=(), lonely=None):
    """Binary counts of 240 cells in 4 groups of different sizes, each accessible in its own block of features, so the
    group components are well apart. Cells in empty have no counts; lonely has counts only in features no other cell
    has."""
    rng = np.random.default_rng(3)
    sizes, rates = [100, 70, 45, 25], [0.25, 0.2, 0.15, 0.1]
    group = np.repeat(np.arange(4), sizes)
    p = np.full((4, 600), 0.02)
    for g in range(4):
        p[g, g * 150:(g + 1) * 150] = rates[g]
    dense = (rng.random((240, 600)) < p[group]).astype(np.float32)
    dense[list(empty)] = 0
    if lonely is not None:
        dense[:, :2] = 0
        dense[lonely] = 0
        dense[lonely, :2] = 1
    return sp.csr_matrix(dense)


def snapatac2(counts, n_comps, weighted_by_sd=False, **kwargs):
    return snap.tl.spectral(ad.AnnData(X=counts.astype(np.float64)), n_comps=n_comps, features=None, random_state=0,
                            weighted_by_sd=weighted_by_sd, inplace=False, **kwargs)


def same_span(a, b):
    """Orthonormal columns spanning the same space (eigenvectors are unique up to sign and to rotations within an
    eigenvalue's space)."""
    return np.allclose(np.linalg.svd(a.T @ b, compute_uv=False), 1, atol=1e-6)


def idf_weighted(counts):
    """counts x log(n / df), the weighting snapATAC2's cosine spectral applies by itself (2.10: log(n / df), not its
    idf() helper's log(n / (1 + df)))."""
    df = np.bincount(counts.indices, minlength=counts.shape[1])
    weighted = counts.astype(np.float64)
    weighted.data *= np.log(counts.shape[0] / np.maximum(df, 1))[weighted.indices]
    return sp.csr_matrix(weighted)


def test_degrees_are_exactly_zero_for_isolated_cells_in_any_blocks():
    counts = clustered(empty=[5], lonely=200)
    degree = spectral.degrees(counts)
    assert np.allclose(spectral.degrees(counts, block_nnz=500), degree, rtol=1e-12, atol=0)
    assert degree[5] == 0 and degree[200] == 0 and (np.delete(degree, [5, 200]) > 0.01).all()


def test_cpu_spectral_has_feature_weights_of_one():
    counts = clustered()
    evals, evecs = spectral.spectral_cpu(counts, 10, weighted_by_sd=False)
    ref_evals, ref_evecs = snapatac2(counts, 10, feature_weights=np.ones(counts.shape[1]))
    assert np.allclose(evals, ref_evals, rtol=0, atol=1e-10)
    assert same_span(evecs[:, :4], ref_evecs[:, :4])
    weighted_evals, _ = spectral.spectral_cpu(counts, 10)
    ref_weighted = snapatac2(counts, 10, weighted_by_sd=True, feature_weights=np.ones(counts.shape[1]))[0]
    assert np.allclose(weighted_evals, ref_weighted, rtol=0, atol=1e-10)


def test_cpu_spectral_of_an_idf_weighted_matrix_is_snapatac2s_own():
    """The IDF moved to the normalisation step: snapATAC2's spectral of the counts, with its own weighting, is the
    spectral step's of the IDF-weighted counts."""
    counts = clustered()
    evals, evecs = spectral.spectral_cpu(idf_weighted(counts), 10, weighted_by_sd=False)
    ref_evals, ref_evecs = snapatac2(counts, 10)
    assert np.allclose(evals, ref_evals, rtol=0, atol=1e-10)
    assert same_span(evecs[:, :4], ref_evecs[:, :4])


def test_cpu_spectral_drops_only_the_empty_cells_components():
    """snapATAC2 gives each cell without counts an eigenvalue-1 component, mixed with the trivial one; without them,
    its embedding of the other cells is the CPU path's."""
    empty = [5, 77, 150]
    counts = clustered(empty=empty)
    connected = np.ones(240, dtype=bool)
    connected[empty] = False
    ones = np.ones(counts.shape[1])
    full_evals, full_evecs = snapatac2(counts, 12, feature_weights=ones)
    evals, evecs = spectral.spectral_cpu(counts, 12, weighted_by_sd=False)
    assert np.allclose(full_evals[:4], 1) and full_evals[4] < 0.99, "snapATAC2: the trivial and 3 empty cells'"
    assert np.isclose(evals[0], 1) and evals[1] < 0.99, "the trivial component only"
    assert not evecs[empty].any()
    # eigsh keeps the eigenvalues of largest magnitude: snapATAC2's 8 others are the CPU path's 8 largest of 11
    others = evals[1:][np.argsort(-np.abs(evals[1:]))][:8]
    assert np.allclose(np.sort(others)[::-1], full_evals[4:], rtol=0, atol=1e-8)
    assert same_span(evecs[connected, 1:4], full_evecs[connected, 4:7]), "the group components"


def test_cpu_spectral_embeds_isolated_cells_at_the_origin():
    """Cells without values, or with values only in features no other cell has (snapATAC2 fails on those), are at
    the origin; the others get the eigenvalues of the cosine graph's normalised operator on them."""
    isolated = [5, 77, 150, 200]
    counts = idf_weighted(clustered(empty=isolated[:3], lonely=200))
    evals, evecs = spectral.spectral_cpu(counts, 10, weighted_by_sd=False)
    assert np.isfinite(evecs).all() and not evecs[isolated].any()
    x = counts.toarray()
    x /= np.maximum(np.linalg.norm(x, axis=1, keepdims=True), 1e-12)
    a = x @ x.T
    np.fill_diagonal(a, 0)
    degree = a.sum(axis=1)
    keep = degree > 1e-8
    assert keep.sum() == 236
    reference = np.linalg.eigvalsh(a[keep][:, keep] / np.sqrt(np.outer(degree[keep], degree[keep])))
    reference = np.sort(reference[np.argsort(-np.abs(reference))][:10])[::-1]
    assert np.allclose(evals, reference, rtol=0, atol=1e-8)


def test_main_treats_stored_zeros_as_no_values(tmp_path):
    """A row of stored zeros has no length to scale to: snapATAC2 fails on it (ARPACK error -9999)."""
    counts = clustered(empty=[5])
    counts.data[counts.indptr[9]:counts.indptr[10]] = 0
    ad.AnnData(X=counts).write_h5ad(tmp_path / "atac.h5ad")
    assert spectral.main(["--adata", str(tmp_path / "atac.h5ad"), "--prefix", str(tmp_path / "out"),
                          "--n-comps", "6"]) == 0
    embedding = ad.read_h5ad(tmp_path / "out.spectral.h5ad").obsm["X_spectral"]
    summary = json.loads((tmp_path / "out.spectral.json").read_text())
    assert summary["n_isolated"] == 2
    assert np.isfinite(embedding).all() and not embedding[[5, 9]].any() and embedding[[0, 1]].any(axis=1).all()


def test_main_refuses_negative_values(tmp_path):
    matrix = clustered()
    matrix.data[0] = -1
    ad.AnnData(X=matrix).write_h5ad(tmp_path / "atac.h5ad")
    with pytest.raises(SystemExit, match="negative values"):
        spectral.main(["--adata", str(tmp_path / "atac.h5ad"), "--prefix", str(tmp_path / "out")])


def tied_counts():
    """Binary counts of 50 cells in 40 features, in a fixed shuffled order: 10 without counts, 20 with a total of 2 and
    10 with totals 3 to 12, so every cut below falls among the tied ones."""
    totals = np.random.default_rng(5).permutation([0] * 10 + [2] * 20 + list(range(3, 13)))
    dense = np.zeros((50, totals.size), dtype=np.float32)
    for j, total in enumerate(totals):
        dense[np.arange(total) + j % 7, j] = 1
    return sp.csr_matrix(dense), totals


def ranked(totals, lower, upper, n_features):
    """The selection by hand: features with a positive total, ranked by total and then by position (later is
    higher), without the lowest and highest quantiles, then the n_features highest."""
    order = sorted((j for j in range(totals.size) if totals[j] > 0), key=lambda j: (totals[j], j))
    n = len(order)
    kept = order[int(lower * n):n - int(upper * n)][::-1][:n_features]
    mask = np.zeros(totals.size, dtype=bool)
    mask[kept] = True
    return mask


@pytest.mark.parametrize("lower, upper, n_features", [(0, 0, 25), (0.1, 0.1, 100), (0.1, 0.1, 20)])
def test_selectfeatures_ranks_ties_by_position(tmp_path, monkeypatch, lower, upper, n_features):
    """snapATAC2 2.10 ranks with NumPy's default sort, whose order of ties depends on the CPU (scverse/SnapATAC2#531):
    the script's stable ranking takes tied features by position, on every host. A wrapper shows that select_features
    calls it: this host's default sort may happen to order these ties by position too."""
    calls = []

    def recorded(*args):
        calls.append(args)
        return stable(*args)

    stable = selectfeatures.most_accessible
    monkeypatch.setattr(selectfeatures, "most_accessible", recorded)
    counts, totals = tied_counts()
    ad.AnnData(X=counts, var=pd.DataFrame(index=[f"f{j}" for j in range(totals.size)])).write_h5ad(tmp_path / "a.h5ad")
    assert selectfeatures.main(["--adata", str(tmp_path / "a.h5ad"), "--prefix", str(tmp_path / "out"),
                                "--n-features", str(n_features), "--filter-lower-quantile", str(lower),
                                "--filter-upper-quantile", str(upper)]) == 0
    assert len(calls) == 1
    var = ad.read_h5ad(tmp_path / "out.selectfeatures.h5ad").var
    assert np.array_equal(var["count"].to_numpy(), totals)
    expected = ranked(totals, lower, upper, n_features)
    assert np.array_equal(var["selected"].to_numpy(), expected)
    assert 0 < (expected & (totals == 2)).sum() < 20


@pytest.mark.parametrize("count", [[5, 0, 3, 9, 1, 0, 7, 2], [-2, 0, 4, -1, 6, 3], [4, 2, 8, 6]])
@pytest.mark.parametrize("lower, upper, n_features", [(0, 0, 100), (0.2, 0.2, 100), (0, 0, 3)])
def test_most_accessible_is_snapatac2s_ranking_without_ties(count, lower, upper, n_features):
    count = np.array(count, dtype=np.float64)
    assert np.array_equal(selectfeatures.most_accessible(count, lower, upper, n_features),
                          UPSTREAM_RANKING(count, lower, upper, n_features))


def test_most_accessible_keeps_one_feature_without_counts_as_snapatac2_does():
    """Then the script stops: it needs two selected features."""
    zeros = np.zeros(4)
    assert selectfeatures.most_accessible(zeros, 0, 0, 10).size == UPSTREAM_RANKING(zeros, 0, 0, 10).size == 1
