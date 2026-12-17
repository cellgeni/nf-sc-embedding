"""Tests of the kNN graph script (exact search on both engines) and of UMAP on a given graph. Run inside the scanpy
image, and the GPU ones (-k gpu) inside the rapids-singlecell image on a GPU node."""

import importlib.util
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
GPU = importlib.util.find_spec("rapids_singlecell") is not None


def load(module_path, name):
    spec = importlib.util.spec_from_file_location(name, ROOT / module_path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


neighbors = load("modules/cellgeni/scanpy/neighbors/resources/usr/bin/scanpy_neighbors.py", "scanpy_neighbors")


def write_embedding(path, n=300, dims=10, seed=0):
    """A slim embedding of three clusters, with an unrelated obsm entry first."""
    rng = np.random.default_rng(seed)
    centres = rng.normal(scale=5, size=(3, dims))
    values = (centres[rng.integers(0, 3, n)] + rng.normal(size=(n, dims))).astype(np.float32)
    adata = ad.AnnData(obs=pd.DataFrame(index=[f"cell{i}" for i in range(n)]),
                       obsm={"X_other": np.zeros((n, 2), dtype=np.float32), "X_pca": values})
    adata.write_h5ad(path)
    return values


def exact_neighbours(values, k):
    """Each cell's k - 1 nearest other cells and their distances, by brute force."""
    squared = ((values[:, None, :].astype(np.float64) - values[None, :, :]) ** 2).sum(axis=2)
    np.fill_diagonal(squared, np.inf)
    order = np.argsort(squared, axis=1)[:, : k - 1]
    return order, np.sqrt(np.take_along_axis(squared, order, axis=1))


def graph_rows(distances):
    """Each row's neighbours, sorted by distance, and those distances."""
    distances = distances.tocsr()
    rows = [np.argsort(distances[i].data) for i in range(distances.shape[0])]
    return ([distances[i].indices[r] for i, r in enumerate(rows)],
            [distances[i].data[r] for i, r in enumerate(rows)])


def test_cpu_graph_is_the_exact_one(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    values = write_embedding("embedding.h5ad")
    assert neighbors.main(["--embedding", "embedding.h5ad", "--key", "X_pca", "--prefix", "g",
                           "--n-neighbors", "10"]) == 0
    graph = ad.read_h5ad("g.neighbors.h5ad")
    assert list(graph.obs_names) == [f"cell{i}" for i in range(300)]
    assert graph.uns["neighbors"]["params"]["n_neighbors"] == 10
    assert graph.uns["neighbors"]["params"]["use_rep"] == "X_pca"
    assert graph.obsp["connectivities"].dtype == np.float32
    expected, expected_distances = exact_neighbours(values, 10)
    found, found_distances = graph_rows(graph.obsp["distances"])
    for i in range(300):
        assert list(found[i]) == list(expected[i])
        assert np.allclose(found_distances[i], expected_distances[i], rtol=1e-4)


def test_fewer_cells_than_neighbours_takes_them_all(tmp_path, monkeypatch, caplog):
    monkeypatch.chdir(tmp_path)
    write_embedding("small.h5ad", n=8)
    assert neighbors.main(["--embedding", "small.h5ad", "--key", "X_pca", "--prefix", "g"]) == 0
    graph = ad.read_h5ad("g.neighbors.h5ad")
    assert graph.uns["neighbors"]["params"]["n_neighbors"] == 7
    assert (np.diff(graph.obsp["distances"].tocsr().indptr) == 6).all()
    assert "7 neighbours instead of 15" in caplog.text


def test_missing_values_are_refused(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    write_embedding("embedding.h5ad")
    adata = ad.read_h5ad("embedding.h5ad")
    adata.obsm["X_pca"][3] = np.nan
    adata.write_h5ad("missing.h5ad")
    with pytest.raises(SystemExit, match="missing values"):
        neighbors.main(["--embedding", "missing.h5ad", "--key", "X_pca", "--prefix", "g"])


@pytest.mark.skipif(not GPU, reason="needs the rapids-singlecell image and a GPU")
def test_gpu_graph_equals_cpu_graph(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    write_embedding("embedding.h5ad", n=2000, dims=30)
    assert neighbors.main(["--embedding", "embedding.h5ad", "--key", "X_pca", "--prefix", "cpu"]) == 0
    assert neighbors.main(["--embedding", "embedding.h5ad", "--key", "X_pca", "--prefix", "gpu", "--gpu"]) == 0
    cpu, gpu = ad.read_h5ad("cpu.neighbors.h5ad"), ad.read_h5ad("gpu.neighbors.h5ad")
    cpu_rows, cpu_distances = graph_rows(cpu.obsp["distances"])
    gpu_rows, gpu_distances = graph_rows(gpu.obsp["distances"])
    differ = 0
    for i in range(2000):
        # float32 on the GPU, float64 on the CPU: the sorted distances agree, and a neighbour can differ only where two
        # candidates tie for the last place
        assert np.allclose(cpu_distances[i], gpu_distances[i], rtol=1e-3)
        if set(cpu_rows[i]) != set(gpu_rows[i]):
            differ += 1
            assert np.isclose(cpu_distances[i][-1], gpu_distances[i][-1], rtol=1e-4)
    assert differ <= 10
    difference = abs(cpu.obsp["connectivities"] - gpu.obsp["connectivities"])
    assert (difference > 1e-3).sum() <= 0.005 * cpu.obsp["connectivities"].nnz


umap = load("modules/cellgeni/scanpy/umap/resources/usr/bin/scanpy_umap.py", "scanpy_umap")


def test_umap_matches_the_graph_to_the_embedding_by_cell_name(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    write_embedding("embedding.h5ad")
    assert neighbors.main(["--embedding", "embedding.h5ad", "--key", "X_pca", "--prefix", "g"]) == 0
    graph = ad.read_h5ad("g.neighbors.h5ad")
    shuffled = graph[np.random.default_rng(1).permutation(graph.n_obs)].copy()
    shuffled.write_h5ad("shuffled.neighbors.h5ad")
    for name in ("g", "shuffled"):
        assert umap.main(["--embedding", "embedding.h5ad", "--key", "X_pca", "--neighbors", f"{name}.neighbors.h5ad",
                          "--prefix", name]) == 0
    first, second = ad.read_h5ad("g.umap.h5ad"), ad.read_h5ad("shuffled.umap.h5ad")
    assert list(first.obs_names) == list(second.obs_names) == [f"cell{i}" for i in range(300)]
    assert np.allclose(first.obsm["X_umap"], second.obsm["X_umap"], atol=1e-4)


def test_umap_refuses_a_graph_of_other_cells(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    write_embedding("embedding.h5ad")
    write_embedding("other.h5ad", n=200)
    assert neighbors.main(["--embedding", "other.h5ad", "--key", "X_pca", "--prefix", "other"]) == 0
    with pytest.raises(SystemExit, match="other cells"):
        umap.main(["--embedding", "embedding.h5ad", "--key", "X_pca", "--neighbors", "other.neighbors.h5ad",
                   "--prefix", "u"])


@pytest.mark.skipif(not GPU, reason="needs the rapids-singlecell image and a GPU")
def test_gpu_umap_of_a_graph(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    write_embedding("embedding.h5ad", n=2000, dims=30)
    assert neighbors.main(["--embedding", "embedding.h5ad", "--key", "X_pca", "--prefix", "g", "--gpu"]) == 0
    assert umap.main(["--embedding", "embedding.h5ad", "--key", "X_pca", "--neighbors", "g.neighbors.h5ad",
                      "--prefix", "u", "--gpu"]) == 0
    result = ad.read_h5ad("u.umap.h5ad").obsm["X_umap"]
    assert result.shape == (2000, 2) and np.isfinite(result).all()
