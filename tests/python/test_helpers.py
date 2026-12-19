"""Unit tests of the module scripts' pure helpers. Run inside the scanpy image (pytest installed on the fly):

    python -m pytest tests/python -q
"""

import csv
import importlib.util
import json
import re
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[2]


def load(module_path, name):
    spec = importlib.util.spec_from_file_location(name, ROOT / module_path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


lsi = load("modules/cellgeni/atac/lsi/resources/usr/bin/atac_lsi.py", "atac_lsi")
tfidf = load("modules/cellgeni/atac/tfidf/resources/usr/bin/atac_tfidf.py", "atac_tfidf")
log1pnorm = load("modules/cellgeni/scanpy/log1pnorm/resources/usr/bin/scanpy_log1pnorm.py", "scanpy_log1pnorm")
hvg = load("modules/cellgeni/scanpy/hvg/resources/usr/bin/scanpy_hvg.py", "scanpy_hvg")
label = load("modules/cellgeni/adata/concat/resources/usr/bin/adata_concat_label.py", "adata_concat_label")
plots = load("modules/cellgeni/scanpy/plotembedding/resources/usr/bin/scanpy_plotembedding.py", "plotembedding")
assemble = load("modules/cellgeni/anndata/assemble/resources/usr/bin/anndata_assemble.py", "assemble")
cpu_tsne = load("modules/cellgeni/opentsne/tsne/resources/usr/bin/opentsne_tsne.py", "opentsne_tsne")
gpu_tsne = load("modules/cellgeni/cuml/tsne/resources/usr/bin/cuml_tsne.py", "cuml_tsne")


def test_tfidf_matches_muon_formula():
    counts = sp.csr_matrix(np.array([[1, 0, 3], [0, 0, 0], [2, 2, 0]], dtype=np.float32))
    result = tfidf.tfidf(counts.copy(), scale_factor=1e4).toarray()
    dense = counts.toarray()
    totals = dense.sum(axis=1, keepdims=True)
    tf = np.log1p(np.divide(dense, totals, out=np.zeros_like(dense), where=totals > 0) * 1e4)
    idf = np.log1p(dense.shape[0] / dense.sum(axis=0))
    assert np.allclose(result, tf * idf, atol=1e-5)
    assert not result[1].any(), "an empty cell stays zero"


def test_tfidf_keeps_empty_peaks_zero():
    counts = sp.csr_matrix(np.array([[1, 0], [2, 0]], dtype=np.float32))
    assert not tfidf.tfidf(counts, scale_factor=1e4).toarray()[:, 1].any()


def edge_case_counts():
    """Counts with an empty cell, an empty peak and explicit zeros."""
    counts = sp.random(60, 300, density=0.1, format="csr", dtype=np.float32, random_state=np.random.default_rng(2))
    counts.data = np.ceil(counts.data * 5)
    counts.data[counts.indptr[7]:counts.indptr[8]] = 0
    counts.data[counts.indices == 5] = 0
    counts.data[::17] = 0
    return counts


def same_csr(a, b):
    a.sort_indices()
    b.sort_indices()
    return np.array_equal(a.indptr, b.indptr) and np.array_equal(a.indices, b.indices)


def test_tfidf_in_place_equals_diagonal_products():
    counts = edge_case_counts()
    inv_cell = np.asarray(1 / np.maximum(counts.sum(axis=1), 1)).ravel().astype(np.float32)
    peak_totals = np.asarray(counts.sum(axis=0)).ravel()
    idf = np.log1p(np.where(peak_totals > 0, 60 / np.maximum(peak_totals, 1), 0)).astype(np.float32)
    tf = (sp.diags(inv_cell) @ counts).tocsr()
    tf.data = np.log1p(tf.data * np.float32(1e4))
    expected = (tf @ sp.diags(idf)).tocsr()
    expected.eliminate_zeros()
    result = tfidf.tfidf(counts, scale_factor=1e4)
    assert same_csr(result, expected)
    assert np.array_equal(result.data, expected.data), "the same float32 operations in the same order"


def test_parallel_products_equal_scipy():
    rng = np.random.default_rng(0)
    matrix = sp.random(60, 400, density=0.1, format="csr", dtype=np.float32, random_state=rng)
    operator = lsi.parallel_operator(matrix)
    v, u = rng.standard_normal(400), rng.standard_normal(60)
    assert np.array_equal(operator.matvec(v), matrix @ v)
    assert np.array_equal(operator.rmatvec(u), matrix.T @ u)


def test_parallel_svds_equals_scipy_svds():
    from scipy.sparse.linalg import svds

    matrix = sp.random(80, 300, density=0.2, format="csr", dtype=np.float32, random_state=np.random.default_rng(1))
    u, s, _ = svds(lsi.parallel_operator(matrix), k=10, random_state=3)
    ref_u, ref_s, _ = svds(matrix.astype(np.float64), k=10, random_state=3)
    assert np.allclose(s, ref_s, rtol=1e-12)
    assert np.allclose(np.abs((u * ref_u).sum(axis=0)), 1, atol=1e-10), "same vectors, up to sign"


def test_tfidf_of_selected_peaks_divides_by_every_peak():
    counts = edge_case_counts()
    keep = np.flatnonzero(np.arange(counts.shape[1]) % 3 == 0)
    totals = np.asarray(counts.sum(axis=1)).ravel()
    result = tfidf.tfidf(counts[:, keep], scale_factor=1e4, cell_totals=totals)
    expected = tfidf.tfidf(counts.copy(), scale_factor=1e4)[:, keep]
    assert same_csr(result, expected)
    assert np.array_equal(result.data, expected.data), "the selected columns of the TF-IDF of every peak"


def test_lsi_mask_is_matched_by_name(tmp_path):
    counts = edge_case_counts()
    names = [f"p{j}" for j in range(counts.shape[1])]
    obs = pd.DataFrame(index=[f"c{i}" for i in range(counts.shape[0])])
    ad.AnnData(X=counts, obs=obs, var=pd.DataFrame(index=names)).write_h5ad(tmp_path / "atac.h5ad")
    keep = np.arange(len(names)) % 3 == 0

    def mask(name, selected, index):
        var = pd.DataFrame({"selected": selected}, index=index)
        ad.AnnData(obs=pd.DataFrame(index=pd.Index([], dtype=str)), var=var).write_h5ad(tmp_path / name)

    def run(prefix, selected):
        lsi.main(["--adata", str(tmp_path / "atac.h5ad"), "--prefix", str(tmp_path / prefix),
                  "--selected", str(tmp_path / selected), "--n-comps", "5", "--seed", "0"])
        return ad.read_h5ad(tmp_path / f"{prefix}.lsi.h5ad").obsm["X_lsi"]

    mask("in_order.h5ad", keep, names)
    mask("reversed.h5ad", keep[::-1], names[::-1])
    mask("other.h5ad", keep, [f"q{j}" for j in range(len(names))])
    assert np.array_equal(run("a", "in_order.h5ad"), run("b", "reversed.h5ad"))
    assert json.loads((tmp_path / "a.lsi.json").read_text())["params"]["n_features"] == keep.sum()
    with pytest.raises(SystemExit, match="other features"):
        run("c", "other.h5ad")


def test_tfidf_main_writes_the_selected_peaks_with_every_peaks_totals(tmp_path):
    counts = edge_case_counts()
    names = [f"p{j}" for j in range(counts.shape[1])]
    obs = pd.DataFrame(index=[f"c{i}" for i in range(counts.shape[0])])
    ad.AnnData(X=counts, obs=obs, var=pd.DataFrame(index=names)).write_h5ad(tmp_path / "atac.h5ad")
    keep = np.arange(len(names)) % 3 == 0
    var = pd.DataFrame({"selected": keep[::-1], "count": np.arange(len(names))[::-1]}, index=names[::-1])
    ad.AnnData(obs=pd.DataFrame(index=pd.Index([], dtype=str)), var=var).write_h5ad(tmp_path / "mask.h5ad")
    assert tfidf.main(["--adata", str(tmp_path / "atac.h5ad"), "--prefix", str(tmp_path / "out"),
                       "--selected", str(tmp_path / "mask.h5ad")]) == 0
    out = ad.read_h5ad(tmp_path / "out.tfidf.h5ad")
    expected = tfidf.tfidf(counts.copy(), scale_factor=1e4)[:, np.flatnonzero(keep)]
    assert list(out.var_names) == [n for n, k in zip(names, keep) if k]
    assert list(out.var["count"]) == list(np.flatnonzero(keep)), "the mask's statistics, matched by name"
    assert same_csr(out.X, expected) and np.array_equal(out.X.data, expected.data)
    summary = json.loads((tmp_path / "out.tfidf.json").read_text())
    assert (summary["n_vars_in"], summary["n_vars"]) == (len(names), keep.sum())


def write(path, obs):
    ad.AnnData(obs=obs).write_h5ad(path)


def test_concat_label_added_when_no_input_has_it(tmp_path, capsys):
    a, b = tmp_path / "a.h5ad", tmp_path / "b.h5ad"
    write(a, pd.DataFrame(index=["c1", "c2"]))
    write(b, pd.DataFrame(index=["c3"]))
    assert label.main(["sample", str(a), str(b)]) == 0
    assert capsys.readouterr().out.strip() == "--label sample"


def test_concat_label_skipped_when_every_input_has_it(tmp_path, capsys):
    a, b = tmp_path / "a.h5ad", tmp_path / "b.h5ad"
    write(a, pd.DataFrame({"sample": ["x", "x"]}, index=["c1", "c2"]))
    write(b, pd.DataFrame({"sample": ["y"]}, index=["c3"]))
    assert label.main(["sample", str(a), str(b)]) == 0
    assert capsys.readouterr().out.strip() == ""


def test_concat_label_refused_on_a_mix(tmp_path):
    a, b = tmp_path / "a.h5ad", tmp_path / "b.h5ad"
    write(a, pd.DataFrame({"sample": ["x"]}, index=["c1"]))
    write(b, pd.DataFrame(index=["c3"]))
    with pytest.raises(SystemExit):
        label.main(["sample", str(a), str(b)])


def test_assemble_replaces_an_entry_the_dataset_has_with_a_warning(tmp_path, monkeypatch, caplog):
    ad.AnnData(obs=pd.DataFrame(index=["c1", "c2", "c3"]), obsm={"X_pca": np.zeros((3, 2))}).write_h5ad(
        tmp_path / "data.h5ad")
    ad.AnnData(obs=pd.DataFrame(index=["c3", "c1"]), obsm={"X_pca": np.array([[3.0, 3.0], [1.0, 1.0]])}).write_h5ad(
        tmp_path / "run.h5ad")
    monkeypatch.chdir(tmp_path)
    with caplog.at_level("WARNING"):
        assert assemble.main(["--adata", "data.h5ad", "--embeddings", "run.h5ad", "--names", "pca",
                              "--prefix", "out"]) == 0
    assert "obsm['X_pca'] is already in the dataset object" in caplog.text
    out = ad.read_h5ad(tmp_path / "out.h5ad").obsm["X_pca"]
    assert np.array_equal(out[[0, 2]], [[1, 1], [3, 3]]), "matched by cell name"
    assert np.isnan(out[1]).all(), "a cell the run lacks is NaN"


@pytest.mark.parametrize("store", ["h5ad", "zarr"])
def test_assemble_slim_keeps_obs_and_obsm_and_lists_the_entries(tmp_path, monkeypatch, store):
    data = ad.AnnData(X=sp.random(3, 4, density=0.5, format="csr", dtype=np.float32),
                      obs=pd.DataFrame({"celltype": ["a", "b", "a"]}, index=["c1", "c2", "c3"]))
    getattr(data, f"write_{store}")(tmp_path / f"data.{store}")
    ad.AnnData(obs=pd.DataFrame(index=["c1", "c3"]), obsm={"X_pca": np.ones((2, 2))}).write_h5ad(tmp_path / "pca.h5ad")
    ad.AnnData(obs=pd.DataFrame(index=["c1", "c2", "c3"]), obsm={"X_umap": np.ones((3, 2))}).write_h5ad(
        tmp_path / "umap.h5ad")
    (tmp_path / "pca.json").write_text(json.dumps({"step": "pca", "device": "cpu", "runtime_s": 1.5}))
    (tmp_path / "umap.json").write_text(json.dumps({"step": "umap", "device": "gpu", "runtime_s": 2.0}))
    monkeypatch.chdir(tmp_path)
    assert assemble.main(["--adata", f"data.{store}", "--embeddings", "pca.h5ad", "umap.h5ad",
                          "--names", "pca", "X_umap_pca", "--summaries", "pca.json", "umap.json",
                          "--slim", "--prefix", "out"]) == 0
    out = ad.read_h5ad(tmp_path / "out.h5ad")
    assert out.n_vars == 0 and out.X is None, "no matrix in a slim object"
    assert list(out.obs["celltype"]) == ["a", "b", "a"]
    assert sorted(out.obsm.keys()) == ["X_pca", "X_umap_pca"]
    summary = json.loads((tmp_path / "out.json").read_text())
    assert summary["slim"] and summary["n_obs"] == 3
    assert [(e["key"], e["n_missing"], [s["step"] for s in e["steps"]]) for e in summary["entries"]] == [
        ("X_pca", 1, ["pca"]), ("X_umap_pca", 0, ["umap"])], "without --summary-names, one summary per entry"
    table = pd.read_csv(tmp_path / "out.csv")
    assert list(table.columns) == ["name", "key", "n_dims", "n_missing", "device", "runtime_s"]
    assert table.to_dict("records")[1] == {"name": "X_umap_pca", "key": "X_umap_pca", "n_dims": 2, "n_missing": 0,
                                           "device": "gpu", "runtime_s": 2.0}


@pytest.mark.parametrize("store", ["h5ad", "zarr"])
def test_assemble_takes_named_keys_and_writes_arrays_in_the_dataset_order(tmp_path, monkeypatch, store):
    ad.AnnData(X=sp.random(3, 4, density=0.5, format="csr", dtype=np.float32),
               obs=pd.DataFrame(index=["c1", "c2", "c3"])).write_h5ad(tmp_path / "data.h5ad")
    many = ad.AnnData(X=sp.random(2, 4, density=0.5, format="csr", dtype=np.float32),
                      obs=pd.DataFrame(index=["c3", "c1"]),
                      obsm={"X_a": np.zeros((2, 2)), "X_b": np.array([[3.0, 3.0, 3.0], [1.0, 1.0, 1.0]])})
    getattr(many, f"write_{store}")(tmp_path / f"many.{store}")
    monkeypatch.chdir(tmp_path)
    assert assemble.main(["--adata", "data.h5ad", "--embeddings", f"many.{store}", f"many.{store}",
                          "--names", "b", "X_umap_a", "--keys", "X_b", "X_a", "--slim", "--arrays",
                          "--prefix", "out"]) == 0
    arrays = tmp_path / "out.arrays"
    assert sorted(p.name for p in arrays.iterdir()) == ["X_b.npy", "X_umap_a.npy", "obs_names.txt"]
    assert (arrays / "obs_names.txt").read_text().split() == ["c1", "c2", "c3"]
    b = np.load(arrays / "X_b.npy")
    assert b.dtype == np.float32 and b.shape == (3, 3), "the entry --keys names, not the first one"
    assert np.array_equal(b[[0, 2]], [[1, 1, 1], [3, 3, 3]]) and np.isnan(b[1]).all()
    assert np.array_equal(b, ad.read_h5ad(tmp_path / "out.h5ad").obsm["X_b"], equal_nan=True)
    with pytest.raises(SystemExit, match="no obsm\\['X_c'\\]"):
        assemble.main(["--adata", "data.h5ad", "--embeddings", f"many.{store}", "--names", "c", "--keys", "X_c",
                       "--prefix", "missing"])


def write_graph(path, cells, connectivities, distances, store="h5ad"):
    graph = ad.AnnData(obs=pd.DataFrame(index=cells), obsm={"X_pca": np.ones((len(cells), 2))},
                       obsp={"connectivities": sp.csr_matrix(connectivities), "distances": sp.csr_matrix(distances)})
    getattr(graph, f"write_{store}")(path)


def read_csv_rows(path):
    with open(path, newline="") as f:
        return list(csv.reader(f))


def test_assemble_groups_fields_targets_and_several_summaries(tmp_path, monkeypatch):
    ad.AnnData(X=sp.random(3, 4, density=0.5, format="csr", dtype=np.float32),
               obs=pd.DataFrame(index=["c1", "c2", "c3"])).write_h5ad(tmp_path / "data.h5ad")
    ad.AnnData(obs=pd.DataFrame(index=["c1", "c2", "c3"]),
               obsm={"X_pca": np.arange(6, dtype=np.float32).reshape(3, 2)}).write_h5ad(tmp_path / "pca.h5ad")
    ad.AnnData(obs=pd.DataFrame(index=["c3", "c1"]), obsm={"X_umap": np.array([[3.0, 3.0], [1.0, 1.0]])}).write_h5ad(
        tmp_path / "umap.h5ad")
    write_graph(tmp_path / "graph.h5ad", ["c1", "c2", "c3"], np.eye(3, k=1), np.eye(3, k=1))
    for step, device, runtime in [("preprocess", "cpu", 1.0), ("pca", "gpu", 2.0), ("umap", "cpu", 3.0),
                                  ("neighbors", "gpu", 4.0)]:
        (tmp_path / f"{step}.json").write_text(json.dumps({"step": step, "device": device, "runtime_s": runtime}))
    monkeypatch.chdir(tmp_path)
    assert assemble.main([
        "--adata", "data.h5ad", "--embeddings", "pca.h5ad", "pca.h5ad", "umap.h5ad", "graph.h5ad",
        "--names", "pca", "ext", "pca", "pca", "--keys", "X_pca", "X_pca", "X_umap", "obsp",
        "--targets", "X_pca", "X_ext", "X_umap_pca", "X_pca",
        "--fields", "route=gex:pca;task=pca-01;hvg_n_top_genes=2000", "route=external",
        "embedding=X_pca;task=pca-01.umap", "embedding=X_pca;n_neighbors=15",
        "--groups", "embeddings", "embeddings", "umap", "neighbors",
        "--summaries", "umap.json", "preprocess.json", "pca.json", "neighbors.json",
        "--summary-names", "umap/pca", "embeddings/pca", "embeddings/pca", "neighbors/pca",
        "--slim", "--arrays", "--prefix", "out"]) == 0

    out = ad.read_h5ad(tmp_path / "out.h5ad")
    assert sorted(out.obsm.keys()) == ["X_ext", "X_pca", "X_umap_pca"], "a graph is not in the object"
    assert len(out.obsp) == 0
    assert sorted(p.name for p in tmp_path.glob("out*.csv")) == ["out.embeddings.csv", "out.neighbors.csv",
                                                                 "out.umap.csv"]
    assert sorted(p.name for p in tmp_path.glob("out*.json")) == ["out.embeddings.json", "out.neighbors.json",
                                                                  "out.umap.json"]
    assert read_csv_rows(tmp_path / "out.embeddings.csv") == [
        ["name", "key", "route", "task", "hvg_n_top_genes", "n_dims", "n_missing", "device", "runtime_s"],
        ["pca", "X_pca", "gex:pca", "pca-01", "2000", "2", "0", "gpu", "2.0"],
        ["ext", "X_ext", "external", "", "", "2", "0", "", ""]]
    assert read_csv_rows(tmp_path / "out.umap.csv") == [
        ["name", "key", "embedding", "task", "n_dims", "n_missing", "device", "runtime_s"],
        ["pca", "X_umap_pca", "X_pca", "pca-01.umap", "2", "1", "cpu", "3.0"]]
    assert read_csv_rows(tmp_path / "out.neighbors.csv") == [
        ["name", "embedding", "n_neighbors", "n_missing", "device", "runtime_s"],
        ["pca", "X_pca", "15", "0", "gpu", "4.0"]]

    listing = json.loads((tmp_path / "out.embeddings.json").read_text())
    assert listing["n_obs"] == 3 and listing["slim"] is True
    pca, ext = listing["entries"]
    assert list(pca) == ["name", "key", "route", "task", "hvg_n_top_genes", "n_dims", "n_missing", "device",
                         "runtime_s", "source", "source_key", "steps"]
    assert (pca["source"], pca["source_key"]) == ("pca.h5ad", "X_pca")
    assert [s["step"] for s in pca["steps"]] == ["preprocess", "pca"], "several summaries, in the order given"
    assert ext["steps"] == [] and ext["device"] is None and ext["runtime_s"] is None, "an entry without summaries"
    assert "task" not in ext, "a field only where the entry has it"
    graph = json.loads((tmp_path / "out.neighbors.json").read_text())["entries"][0]
    assert graph == {"name": "pca", "embedding": "X_pca", "n_neighbors": "15", "n_missing": 0, "device": "gpu",
                     "runtime_s": 4.0, "source": "graph.h5ad", "source_key": "obsp",
                     "steps": [{"step": "neighbors", "device": "gpu", "runtime_s": 4.0}]}

    arrays = tmp_path / "out.arrays"
    assert sorted(str(p.relative_to(arrays)) for p in arrays.rglob("*") if p.is_file()) == [
        "embeddings/ext.npy", "embeddings/pca.npy", "neighbors/pca.connectivities.npz",
        "neighbors/pca.distances.npz", "obs_names.txt", "umap/pca.npy"]
    assert np.array_equal(np.load(arrays / "umap" / "pca.npy"), out.obsm["X_umap_pca"], equal_nan=True)
    assert np.array_equal(np.load(arrays / "embeddings" / "ext.npy"), out.obsm["X_ext"])


@pytest.mark.parametrize("store", ["h5ad", "zarr"])
def test_assemble_aligns_a_graph_by_cell_name(tmp_path, monkeypatch, store):
    ad.AnnData(obs=pd.DataFrame(index=["c1", "c2", "c3", "c4"])).write_h5ad(tmp_path / "data.h5ad")
    cells = ["c3", "c1", "c4"]
    connectivities = np.array([[0, 0.5, 0], [0.5, 0, 0.25], [0, 0.25, 0]])
    rows, cols = [0, 0, 1, 1, 2, 2], [1, 2, 0, 2, 0, 1]
    distances = sp.csr_matrix(([1.0, 0.0, 1.0, 2.0, 0.0, 2.0], (rows, cols)), shape=(3, 3))
    assert distances.nnz == 6, "two stored zeros: neighbours at distance 0"
    write_graph(tmp_path / f"graph.{store}", cells, connectivities, distances, store)
    monkeypatch.chdir(tmp_path)
    assert assemble.main(["--adata", "data.h5ad", "--embeddings", f"graph.{store}", "--names", "pca",
                          "--keys", "obsp", "--slim", "--arrays", "--prefix", "out"]) == 0
    arrays = tmp_path / "out.arrays"
    assert sorted(p.name for p in arrays.iterdir()) == ["obs_names.txt", "pca.connectivities.npz",
                                                        "pca.distances.npz"], "without groups, a flat folder"
    positions = [2, 0, 3]
    for kind, given in [("connectivities", sp.csr_matrix(connectivities)), ("distances", distances)]:
        graph = sp.load_npz(arrays / f"pca.{kind}.npz")
        assert graph.format == "csr" and graph.dtype == np.float32 and graph.shape == (4, 4)
        assert graph.nnz == given.nnz, "stored zeros stay stored"
        expected = np.zeros((4, 4))
        expected[np.ix_(positions, positions)] = given.toarray()
        assert np.array_equal(graph.toarray(), expected), "rows and columns in the dataset's cell order"
        assert graph[1].nnz == 0 and graph[:, 1].nnz == 0, "a cell without the graph: an empty row and column"
    assert read_csv_rows(tmp_path / "out.csv") == [["name", "n_missing", "device", "runtime_s"], ["pca", "1", "", ""]]

    write_graph(tmp_path / f"extra.{store}", ["c1", "c9"], np.eye(2), np.eye(2), store)
    with pytest.raises(SystemExit, match="pca: 1 cells are not in the dataset \\(e.g. c9\\)"):
        assemble.main(["--adata", "data.h5ad", "--embeddings", f"extra.{store}", "--names", "pca",
                       "--keys", "obsp", "--arrays", "--prefix", "extra"])


@pytest.mark.parametrize("extra, message", [
    (["--keys", "X_pca", "obsp"], "it needs --arrays"),
    (["--keys", "X_pca", "obsp", "--arrays", "--embeddings", "pca.h5ad", "pca.h5ad"], "has no obsp['connectivities']"),
    (["--fields", "route", ""], "a: malformed field 'route'"),
    (["--fields", "route=gex:pca;", ""], "a: malformed field ''"),
    (["--fields", "=gex:pca", ""], "a: malformed field '=gex:pca'"),
    (["--fields", "", "n_dims=3"], "b: field 'n_dims' is named like a fixed column"),
    (["--fields", "steps=x", ""], "a: field 'steps' is named like a fixed column"),
    (["--fields", "task=a;task=b", ""], "a: field 'task' is given twice"),
    (["--fields", ""], "2 names but 1 fields"),
    (["--groups", "g"], "2 names but 1 groups"),
    (["--targets", "X_t", "X_t"], "target X_t is given to more than one entry"),
    (["--names", "a", "a"], "name a is given twice"),
    (["--names", "a", "a", "--groups", "g", "g"], "name a is given twice in group g"),
    (["--names", "a/x", "b"], "names and groups are not empty and contain no '/'"),
    (["--groups", "g/h", "g"], "names and groups are not empty and contain no '/'"),
    (["--summaries", "a.json", "--summary-names", "c"], "a.json is for c, which is not an entry"),
    (["--groups", "g", "h", "--summaries", "a.json", "--summary-names", "a"], "is for a, which is not an entry"),
    (["--groups", "g", "h", "--summaries", "a.json", "--summary-names", "h/a"], "is for h/a, which is not an entry"),
    (["--summary-names", "a"], "0 summaries but 1 summary names"),
    (["--summaries", "a.json"], "2 names but 1 summaries"),
])
def test_assemble_refusals(tmp_path, monkeypatch, extra, message):
    ad.AnnData(obs=pd.DataFrame(index=["c1", "c2"])).write_h5ad(tmp_path / "data.h5ad")
    ad.AnnData(obs=pd.DataFrame(index=["c1", "c2"]), obsm={"X_pca": np.ones((2, 2))}).write_h5ad(tmp_path / "pca.h5ad")
    write_graph(tmp_path / "graph.h5ad", ["c1", "c2"], np.eye(2), np.eye(2))
    (tmp_path / "a.json").write_text(json.dumps({"step": "pca", "device": "cpu", "runtime_s": 1.0}))
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit, match=re.escape(message)):
        assemble.main(["--adata", "data.h5ad", "--embeddings", "pca.h5ad", "graph.h5ad", "--names", "a", "b",
                       "--prefix", "out"] + extra)


def test_plot_file_names_are_safe():
    assert plots.safe("CD4+ T/cells") == "CD4+_T_cells"
    assert plots.safe("pca-01") == "pca-01"


def test_tsne_neighbourhood_is_the_same_on_both_engines():
    # 3 x perplexity neighbours, and on a small dataset the largest perplexity it allows, as openTSNE does
    assert cpu_tsne.neighbourhood(10_000, 30.0) == (90, 30.0)
    assert cpu_tsne.neighbourhood(61, 30.0) == (60, 20.0)
    assert cpu_tsne.neighbourhood(50, 30.0) == (49, 49 / 3)
    for n_obs, perplexity in [(10_000, 30.0), (61, 30.0), (50, 30.0), (5_000, 12.5)]:
        assert gpu_tsne.neighbourhood(n_obs, perplexity) == cpu_tsne.neighbourhood(n_obs, perplexity)


def test_plot_genes_found_by_id_or_symbol():
    var_names = pd.Index(["ENSG01", "ENSG02", "ENSG03"])
    symbols = pd.Index(["CD3E", "MS4A1", "MS4A1"])
    found = plots.gene_positions(["ENSG03", "CD3E", "MS4A1", "NOPE"], var_names, symbols)
    assert found == {"ENSG03": 2, "CD3E": 0, "MS4A1": 1}
    assert plots.gene_positions(["CD3E"], var_names, None) == {}


@pytest.mark.skipif(importlib.util.find_spec("cupy") is None, reason="needs the rapids-singlecell image and a GPU")
def test_gpu_spectral_embeds_isolated_cells_at_the_origin():
    spectral = load("modules/cellgeni/cupy/spectral/resources/usr/bin/cupy_spectral.py", "cupy_spectral")
    dense = sp.random(150, 400, density=0.05, dtype=np.float32, random_state=np.random.default_rng(7)).toarray()
    dense[dense > 0] = 1
    isolated = [3, 50, 99, 120]
    dense[isolated] = 0
    dense[:, :3] = 0
    dense[120, :3] = 1  # counts, but only in features no other cell has
    counts = sp.csr_matrix(dense)
    evals, evecs = spectral.spectral_gpu(counts, n_comps=10)
    # The operator, dense: cosine similarity of the rows without self-loops, degree-normalised (feature weights of one)
    x = counts.toarray().astype(np.float64)
    norms = np.linalg.norm(x, axis=1)
    x[norms > 0] /= norms[norms > 0, None]
    a = x @ x.T
    np.fill_diagonal(a, 0)
    degree = a.sum(axis=1)
    scale = np.where(degree > 1e-8, 1 / np.sqrt(np.maximum(degree, 1e-8)), 0)
    reference = np.linalg.eigvalsh(scale[:, None] * a * scale[None, :])
    reference = np.sort(reference[np.argsort(-np.abs(reference))][:10])[::-1]
    assert np.isclose(evals[0], 1, atol=1e-5)
    assert np.allclose(evals[:5], reference[:5], rtol=1e-4, atol=1e-6)
    assert np.isfinite(evecs).all() and not evecs[isolated].any()


def rna_counts(tmp_path, n_empty=40):
    """Counts of 200 cells x 300 genes, the first n_empty without counts, with a batch column, written to counts.h5ad."""
    rng = np.random.default_rng(6)
    counts = rng.poisson(rng.gamma(0.5, 2.0, size=300), size=(200, 300)).astype(np.float32)
    counts[:, :n_empty] = 0
    obs = pd.DataFrame({"batch": np.repeat(["a", "b"], 100)}, index=[f"c{i}" for i in range(200)])
    data = ad.AnnData(X=sp.csr_matrix(counts), obs=obs, var=pd.DataFrame(index=[f"g{j}" for j in range(300)]))
    data.write_h5ad(tmp_path / "counts.h5ad")
    return data


def scanpy_recipe(data, flavor, n_top_genes, batch_key=None):
    """scanpy's standard recipe in one go: genes without counts left out, normalize_total to 1e4, log1p, highly
    variable genes (seurat_v3 on the counts), then the selected genes' log-normalised values."""
    import scanpy as sc

    counts = data.X
    expressed = np.bincount(counts.indices[counts.data != 0], minlength=data.n_vars) > 0
    adata = ad.AnnData(X=counts.copy(), obs=data.obs[[]].copy(), var=pd.DataFrame(index=data.var_names))
    if batch_key:
        adata.obs[batch_key] = pd.Categorical(data.obs[batch_key].astype(str).to_numpy())
    adata = adata[:, expressed].copy()
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, flavor=flavor, n_top_genes=n_top_genes, batch_key=batch_key,
                                layer="counts" if flavor == "seurat_v3" else None)
    return adata[:, adata.var["highly_variable"].to_numpy()].copy()


@pytest.mark.parametrize("flavor, batch_key", [("seurat", None), ("cell_ranger", None), ("seurat_v3", None),
                                               ("seurat", "batch"), ("seurat_v3", "batch")])
def test_log1pnorm_then_hvg_equals_scanpys_recipe(tmp_path, flavor, batch_key):
    """Normalise, then select (select_on: normalized), as two tasks: the genes and values of scanpy's recipe."""
    data = rna_counts(tmp_path)
    assert log1pnorm.main(["--adata", str(tmp_path / "counts.h5ad"), "--prefix", str(tmp_path / "n"),
                           "--target-sum", "10000"]) == 0
    args = ["--adata", str(tmp_path / "counts.h5ad"), "--prefix", str(tmp_path / "h"), "--normalized",
            str(tmp_path / "n.log1pnorm.h5ad"), "--flavor", flavor, "--n-top-genes", "100"]
    assert hvg.main(args + (["--batch-key", batch_key] if batch_key else [])) == 0
    out = ad.read_h5ad(tmp_path / "h.hvg.h5ad")
    ref = scanpy_recipe(data, flavor, 100, batch_key)
    assert list(out.var_names) == list(ref.var_names) and not set(out.var_names) & set(data.var_names[:40])
    assert out.X.dtype == np.float32 and np.array_equal(out.X.toarray(), ref.X.toarray())
    assert list(out.obs_names) == list(data.obs_names)


def test_hvg_mask_then_log1pnorm_equals_scanpys_recipe(tmp_path):
    """Select on the counts, then normalise (select_on: counts), as two tasks: seurat_v3 gives the recipe's genes and
    values, with each cell's total over every gene."""
    data = rna_counts(tmp_path)
    assert hvg.main(["--adata", str(tmp_path / "counts.h5ad"), "--prefix", str(tmp_path / "h"), "--flavor",
                     "seurat_v3", "--n-top-genes", "100"]) == 0
    mask = ad.read_h5ad(tmp_path / "h.hvg.h5ad")
    assert mask.n_obs == 0 and mask.n_vars == 300 and mask.var["selected"].sum() == 100
    empty = np.asarray(data.X.sum(axis=0)).ravel() == 0  # the first 40, and a few the low rates leave empty
    assert empty[:40].all() and (mask.var["variances"].isna().to_numpy() == empty).all(), \
        "genes without counts get no statistics"
    assert log1pnorm.main(["--adata", str(tmp_path / "counts.h5ad"), "--prefix", str(tmp_path / "n"),
                           "--target-sum", "10000", "--selected", str(tmp_path / "h.hvg.h5ad")]) == 0
    out = ad.read_h5ad(tmp_path / "n.log1pnorm.h5ad")
    ref = scanpy_recipe(data, "seurat_v3", 100)
    assert list(out.var_names) == list(ref.var_names)
    assert np.array_equal(out.X.toarray(), ref.X.toarray())
    assert "variances" in out.var and "selected" not in out.var


def test_hvg_aligns_the_normalised_object_by_name(tmp_path):
    rna_counts(tmp_path)
    log1pnorm.main(["--adata", str(tmp_path / "counts.h5ad"), "--prefix", str(tmp_path / "n")])
    normalized = ad.read_h5ad(tmp_path / "n.log1pnorm.h5ad")
    normalized[::-1, ::-1].copy().write_h5ad(tmp_path / "shuffled.h5ad")
    for name, source in [("a", "n.log1pnorm.h5ad"), ("b", "shuffled.h5ad")]:
        hvg.main(["--adata", str(tmp_path / "counts.h5ad"), "--prefix", str(tmp_path / name), "--normalized",
                  str(tmp_path / source), "--n-top-genes", "50"])
    a, b = (ad.read_h5ad(tmp_path / f"{n}.hvg.h5ad") for n in "ab")
    assert list(a.var_names) == list(b.var_names) and np.array_equal(a.X.toarray(), b.X.toarray())


@pytest.mark.skipif(importlib.util.find_spec("rapids_singlecell") is None, reason="needs the rapids-singlecell image")
def test_gpu_pca_leaves_out_genes_without_values(tmp_path):
    pca = {"cpu": load("modules/cellgeni/scanpy/pca/resources/usr/bin/scanpy_pca.py", "scanpy_pca"),
           "gpu": load("modules/cellgeni/rapidssinglecell/pca/resources/usr/bin/rapidssinglecell_pca.py",
                       "rapidssinglecell_pca")}
    counts = np.random.default_rng(5).poisson(1.0, size=(200, 50)).astype(np.float32)
    counts[:, 7] = 0
    ad.AnnData(X=sp.csr_matrix(np.log1p(counts))).write_h5ad(tmp_path / "prepared.h5ad")
    for device in ("cpu", "gpu"):
        args = ["--adata", str(tmp_path / "prepared.h5ad"), "--prefix", str(tmp_path / device), "--n-comps", "10"]
        assert pca[device].main(args) == 0
    cpu, gpu = (ad.read_h5ad(tmp_path / f"{device}.pca.h5ad") for device in ("cpu", "gpu"))
    assert gpu.obsm["X_pca"].shape == (200, 10)
    assert not gpu.varm["PCs"][7].any()
    assert np.allclose(gpu.uns["pca"]["variance_ratio"], cpu.uns["pca"]["variance_ratio"], rtol=1e-3)


bench = load("modules/cellgeni/scibmetrics/benchmark/resources/usr/bin/scibmetrics_benchmark.py", "bench")
collect = load("modules/cellgeni/scibmetrics/collect/resources/usr/bin/scibmetrics_collect.py", "collect")


def test_scib_labels_are_values_neither_missing_nor_blank():
    obs = pd.DataFrame({"celltype": pd.Categorical(["T", None, "B", " ", ""])})
    assert bench.has_label(obs, "celltype").tolist() == [True, False, True, False, False]
    assert not bench.has_label(obs, "nope").any()


def test_scib_table_without_labels_has_no_total(tmp_path, monkeypatch):
    rows = [("a", "iLISI", 0.2), ("a", "KBET (global)", 0.5), ("b", "iLISI", 0.4), ("b", "KBET (global)", 0.6)]
    for run in ("a", "b"):
        pd.DataFrame([{"run": r, "metric": m, "type": "Batch correction", "value": v} for r, m, v in rows if r == run]
                     ).to_csv(tmp_path / f"{run}.csv", index=False)
    monkeypatch.chdir(tmp_path)
    assert collect.main(["--scores", "a.csv", "b.csv", "--prefix", "ds"]) == 0
    table = pd.read_csv(tmp_path / "ds.scib.csv", index_col="run")
    assert table.index.tolist() == ["b", "a"], "sorted by batch correction when there is no total"
    assert table["Bio conservation"].isna().all() and table["Total"].isna().all()
    assert table.loc["b", "Batch correction"] == pytest.approx(0.5)
    assert (tmp_path / "ds.scib.svg").exists()


@pytest.mark.skipif(importlib.util.find_spec("scib_metrics") is None, reason="needs the scib-metrics image")
@pytest.mark.parametrize("labels, batches, metrics, n_cells", [
    (["T", "B"] * 60 + [None] * 80, ["s1", "s1", "s2", "s2"] * 50, "all", 120),
    (["T", "B"] * 60 + [None] * 80, ["s1"] * 120 + ["s2"] * 80, "bio conservation", 120),
    ([None] * 200, ["s1", "s2"] * 100, "label-free", 200),
])
def test_scib_scores_the_labelled_cells(tmp_path, monkeypatch, labels, batches, metrics, n_cells):
    cells = [f"c{i}" for i in range(200)]
    obs = pd.DataFrame({"celltype": pd.Categorical(labels), "batch": batches}, index=cells)
    ad.AnnData(obs=obs).write_h5ad(tmp_path / "data.h5ad")
    values = np.random.default_rng(0).normal(size=(200, 10)).astype(np.float32)
    ad.AnnData(obs=pd.DataFrame(index=cells), obsm={"X_pca": values}).write_h5ad(tmp_path / "run.h5ad")
    monkeypatch.chdir(tmp_path)
    assert bench.main(["--adata", "data.h5ad", "--embedding", "run.h5ad", "--baseline", "run.h5ad", "--name", "pca",
                       "--batch-key", "batch", "--label-key", "celltype", "--prefix", "out"]) == 0
    summary = json.loads((tmp_path / "out.scib.json").read_text())
    assert (summary["metrics"], summary["n_cells"]) == (metrics, n_cells)
    assert summary["n_labelled"] == sum(label is not None for label in labels)
    scores = pd.read_csv(tmp_path / "out.scib.csv")
    kinds = set(scores["type"])
    assert kinds == {"all": {"Bio conservation", "Batch correction"}, "bio conservation": {"Bio conservation"},
                     "label-free": {"Batch correction"}}[metrics]
    if metrics == "label-free":
        assert set(scores["metric"]) == {"iLISI", "KBET (global)", "PCR comparison"}


@pytest.mark.skipif(importlib.util.find_spec("scib_metrics") is None, reason="needs the scib-metrics image")
def test_scib_scores_one_sample_without_baseline_or_batch_column(tmp_path, monkeypatch):
    # a single sample: no batch column (pooling adds it) and no baseline (EVALUATE gives one only with two batches);
    # the slim objects have no X, from which scib-metrics would otherwise compute a PCA
    cells = [f"c{i}" for i in range(200)]
    obs = pd.DataFrame({"celltype": pd.Categorical(["T", "B", "NK", "Mono"] * 50)}, index=cells)
    ad.AnnData(obs=obs).write_h5ad(tmp_path / "data.h5ad")
    values = np.random.default_rng(0).normal(size=(200, 10)).astype(np.float32)
    ad.AnnData(obs=pd.DataFrame(index=cells), obsm={"X_pca": values}).write_h5ad(tmp_path / "run.h5ad")
    monkeypatch.chdir(tmp_path)
    assert bench.main(["--adata", "data.h5ad", "--embedding", "run.h5ad", "--name", "pca", "--batch-key", "sample",
                       "--label-key", "celltype", "--prefix", "out"]) == 0
    summary = json.loads((tmp_path / "out.scib.json").read_text())
    assert summary["metrics"] == "bio conservation"
    assert set(pd.read_csv(tmp_path / "out.scib.csv")["type"]) == {"Bio conservation"}


@pytest.mark.skipif(importlib.util.find_spec("scib_metrics") is None, reason="needs the scib-metrics image")
def test_stratified_sample_keeps_every_label():
    labels = pd.Series(["a"] * 90 + ["b"] * 9 + ["c"], dtype="category")
    keep = bench.stratified(labels, 0.1, seed=0)
    kept = labels.iloc[keep]
    assert set(kept) == {"a", "b", "c"}
    assert (kept == "a").sum() == 9
    assert np.array_equal(keep, bench.stratified(labels, 0.1, seed=0)), "seeded"
