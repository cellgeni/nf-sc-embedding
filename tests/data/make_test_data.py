#!/usr/bin/env python3
"""Generate the small synthetic datasets used by nf-sc-embedding tests.

Deterministic (fixed seeds) and structured (cell types with distinct expression and
accessibility programs) so embeddings and their scores have structure to find. Regenerate with:

    module load cellgen/uv
    uv run --no-project --python 3.12 --with anndata==0.13.4 --with h5py --with scipy --with "pandas<3" \
        tests/data/make_test_data.py tests/data

pandas is pinned below 3: with pandas 3, anndata >= 0.12 writes string indices as `nullable-string-array`,
which older anndata versions (and the legacy images) cannot read.

Outputs. The sheets (samplesheet_*.csv, embeddings_gex.csv) are in git; the data files are in iRODS, listed in
irods.csv and downloaded with tests/fetch_data.nf (tests/scripts/upload_test_data.sh uploads a new version):
    rna.h5ad              S1 RNA counts in X (int32), obs: celltype, leiden (digit labels), batch
    atac.h5ad             S1 ATAC peak counts, same barcodes as rna.h5ad (paired), 20 all-zero peaks
    rna_s2.h5ad           S2 RNA counts; shares 50 barcodes with S1 (tests barcode suffixing)
    atac_s2.h5ad          S2 ATAC peak counts, the barcodes of rna_s2.h5ad in another order (paired, as separately
                          made files can be: shared-cell runs reorder one modality)
    rna_layercounts.h5ad  S1 RNA with log-normalised X and counts in layers['counts']
    multiome/filtered_feature_bc_matrix.h5   S1 as a 10x multiome .h5 (Gene Expression + Peaks)
    rna_mtx/              S2 RNA as a 10x mtx folder (matrix.mtx.gz, barcodes.tsv.gz, features.tsv.gz)
    metadata.csv          barcode,sample_id,annotation,cluster for S1/S2; drops ~10% of S1 cells,
                          adds 3 barcodes absent from the data
    metadata_S2.csv       the S2 rows of metadata.csv without the sample_id column (per-sample metadata)
    embeddings.h5ad       S1's cells with two embeddings and no matrix: obsm X_pca (30 components of S1's log
                          counts) and X_scvi (10 noisy dimensions set by cell type), and S1's obs
    embeddings_s2.zarr    the same for S2's cells, as a .zarr store
    samplesheet_*.csv     inputs for the test profiles (paths relative to the repository root)
    embeddings_gex.csv    the embeddings sheet of test_embeddings: both embeddings of S1 (with parameters) and of S2
    spatial.h5ad          P1, a 480-cell slice of a spatial panel (360 genes): counts in X (int32), the cells'
                          coordinates in obsm['spatial'] (micrometres), obs: celltype, domain. Three domains in bands
                          across x, each with its own mix of cell types and 20 genes of its own; every cell also holds
                          some of its neighbours' counts (segmentation spillover)
    spatial_s2.h5ad       P2, another slice in the same coordinate frame, its domains in the reverse order: a
                          neighbour graph that spanned both slices would join cells of different domains
    velocyto.h5ad         V1, 300 cells and 400 genes with each gene's spliced, unspliced and ambiguous counts in
                          layers (int32, as STARsolo's Velocyto gives them) and their sum in X, obs: celltype, leiden,
                          batch. Cell types differ in their transcription rates, and genes in their splicing and
                          degradation rates, so each gene has its own unspliced share
    velocyto_s2.h5ad      V2, 200 more cells of the same kind
"""

import gzip
import sys
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

N_TYPES = 5
TYPE_NAMES = np.array(["T", "B", "NK", "Mono", "DC"])
N_GENES = 1000
N_PEAKS = 3000
N_ZERO_PEAKS = 20


def barcodes(rng: np.random.Generator, n: int) -> np.ndarray:
    """Random, unique 10x-style barcodes (16 nt + '-1')."""
    seen: set[str] = set()
    while len(seen) < n:
        seen.add("".join(rng.choice(list("ACGT"), 16)) + "-1")
    return np.array(sorted(seen))


def rna_counts(rng: np.random.Generator, types: np.ndarray) -> sp.csr_matrix:
    """Negative-binomial-like counts with 60 marker genes per cell type."""
    base = rng.gamma(0.3, 0.4, size=N_GENES)
    profiles = np.tile(base, (N_TYPES, 1))
    for t in range(N_TYPES):
        markers = np.arange(t * 60, (t + 1) * 60)
        profiles[t, markers] *= rng.uniform(4, 12, size=markers.size)
    library = rng.lognormal(mean=0.0, sigma=0.35, size=types.size)[:, None]
    mean = profiles[types] * library
    lam = rng.gamma(shape=5.0, scale=mean / 5.0)  # gamma-Poisson mixture
    return sp.csr_matrix(rng.poisson(lam).astype(np.int32))


def atac_counts(rng: np.random.Generator, types: np.ndarray) -> sp.csr_matrix:
    """Sparse accessibility with 200 type-specific peaks per type and empty peaks at the end."""
    rate = np.full((N_TYPES, N_PEAKS), 0.02)
    for t in range(N_TYPES):
        rate[t, t * 200 : (t + 1) * 200] = 0.35
    rate[:, N_PEAKS - N_ZERO_PEAKS :] = 0.0
    depth = rng.lognormal(0.0, 0.3, size=types.size)[:, None]
    return sp.csr_matrix(rng.poisson(rate[types] * depth).astype(np.int32))


def gene_names() -> np.ndarray:
    names = np.array([f"GENE{i:04d}" for i in range(N_GENES)], dtype=object)
    names[[10, 11]] = "DUPGENE"  # duplicated symbol: exercises --make-unique
    return names


def peak_names() -> np.ndarray:
    return np.array([f"chr{1 + i // 1000}:{(i % 1000) * 1000 + 1}-{(i % 1000) * 1000 + 500}" for i in range(N_PEAKS)])


def write_10x_h5(path: Path, obs_names, gene_ids, genes, peaks, rna: sp.csr_matrix, atac: sp.csr_matrix) -> None:
    """Minimal Cell Ranger ARC-style filtered_feature_bc_matrix.h5 (features x cells, CSC)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    mat = sp.vstack([rna.T, atac.T]).tocsc()
    n_feat = len(genes) + len(peaks)
    with h5py.File(path, "w") as f:
        g = f.create_group("matrix")
        g["barcodes"] = np.array([b.encode() for b in obs_names])
        gz = {"compression": "gzip", "compression_opts": 4}
        g.create_dataset("data", data=mat.data.astype(np.int32), **gz)
        g.create_dataset("indices", data=mat.indices.astype(np.int64), **gz)
        g.create_dataset("indptr", data=mat.indptr.astype(np.int64), **gz)
        g["shape"] = np.array(mat.shape, dtype=np.int32)
        fe = g.create_group("features")
        fe["id"] = np.array([x.encode() for x in list(gene_ids) + list(peaks)])
        fe["name"] = np.array([x.encode() for x in list(genes) + list(peaks)])
        fe["feature_type"] = np.array([b"Gene Expression"] * len(genes) + [b"Peaks"] * len(peaks))
        fe["genome"] = np.array([b"GRCh38"] * n_feat)
        fe["_all_tag_keys"] = np.array([b"genome"])


def write_10x_mtx(folder: Path, obs_names, gene_ids, genes, counts: sp.csr_matrix) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    with gzip.open(folder / "matrix.mtx.gz", "wb") as fh:
        scipy.io.mmwrite(fh, sp.coo_matrix(counts.T), field="integer")
    with gzip.open(folder / "barcodes.tsv.gz", "wt") as fh:
        fh.write("\n".join(obs_names) + "\n")
    with gzip.open(folder / "features.tsv.gz", "wt") as fh:
        fh.write("".join(f"{i}\t{n}\tGene Expression\n" for i, n in zip(gene_ids, genes)))


def embeddings_of(counts: sp.csr_matrix, types: np.ndarray, obs: pd.DataFrame, rng: np.random.Generator) -> ad.AnnData:
    """A slim object of two embeddings of a sample: 30 principal components of its log-normalised counts (X_pca), and
    10 dimensions set by cell type plus noise (X_scvi, standing in for an embedding computed elsewhere)."""
    x = counts.astype(np.float64).multiply(1e4 / np.asarray(counts.sum(axis=1)).clip(min=1)).toarray()
    x = np.log1p(x)
    x -= x.mean(axis=0)
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    centres = rng.normal(0, 3, size=(N_TYPES, 10))
    scvi = centres[types] + rng.normal(0, 1, size=(types.size, 10))
    return ad.AnnData(
        obs=obs.copy(),
        obsm={"X_pca": (u[:, :30] * s[:30]).astype(np.float32), "X_scvi": scvi.astype(np.float32)},
    )


def spatial_slice(rng: np.random.Generator, name: str, order: list[int]) -> ad.AnnData:
    """One slice of a spatial panel: a jittered 24 x 20 grid of cells, 10 um apart, in three domains (bands across x,
    in the given order), each with its own mix of cell types and 20 genes of its own. Every cell also holds 15% of the
    mean counts of its four nearest neighbours, as segmentation spillover does."""
    n_panel, per_domain = 360, 20
    mixes = np.array([[0.45, 0.45, 0.05, 0.025, 0.025], [0.05, 0.05, 0.45, 0.4, 0.05], [0.3, 0.05, 0.05, 0.3, 0.3]])
    gx, gy = np.meshgrid(np.arange(24), np.arange(20))
    xy = np.column_stack([gx.ravel(), gy.ravel()]) * 10.0 + rng.uniform(-3, 3, size=(gx.size, 2))
    band = np.minimum((xy[:, 0] // 80).astype(int), 2)
    domains = np.array(order)[band]
    types = np.array([rng.choice(N_TYPES, p=mixes[d]) for d in domains])
    counts = rna_counts(rng, types)[:, :n_panel].toarray().astype(np.float64)
    for d in range(3):
        genes = np.arange(300 + d * per_domain, 300 + (d + 1) * per_domain)
        cells = np.flatnonzero(domains == d)
        counts[np.ix_(cells, genes)] += rng.poisson(1.5, size=(cells.size, genes.size))
    distances = ((xy[:, None, :] - xy[None, :, :]) ** 2).sum(axis=2)
    nearest = np.argsort(distances, axis=1)[:, 1:5]
    spill = rng.poisson(0.15 * counts[nearest].mean(axis=1))
    x = sp.csr_matrix((counts + spill).astype(np.int32))
    obs = pd.DataFrame(
        {"celltype": pd.Categorical(TYPE_NAMES[types]), "domain": pd.Categorical(np.array(["A", "B", "C"])[domains])},
        index=pd.Index([f"{name}-{i:04d}" for i in range(gx.size)], name=None),
    )
    var = pd.DataFrame({"gene_ids": [f"ENSG{i:011d}" for i in range(n_panel)]},
                       index=pd.Index(gene_names()[:n_panel], name=None))
    var.index = ad.utils.make_index_unique(var.index.astype(str))
    return ad.AnnData(x, obs=obs, var=var, obsm={"spatial": xy.astype(np.float32)})


def velocyto_sample(rng: np.random.Generator, n_cells: int) -> ad.AnnData:
    """One sample's spliced, unspliced and ambiguous counts per gene, as STARsolo's Velocyto gives them, with their
    sum in X. Each cell type has its own transcription rates (40 marker genes each), drawn for each cell from a gamma
    distribution; each gene has a splicing rate beta and a degradation rate gamma, so a cell's mean unspliced counts of
    a gene are its rate / beta and its spliced ones rate / gamma. Ambiguous molecules are a tenth as many as the
    unspliced ones."""
    n_genes = 400
    types = np.sort(rng.integers(0, N_TYPES, n_cells))
    profiles = np.tile(rng.gamma(0.5, 0.6, size=n_genes), (N_TYPES, 1))
    for t in range(N_TYPES):
        markers = np.arange(t * 40, (t + 1) * 40)
        profiles[t, markers] *= rng.uniform(4, 12, size=markers.size)
    beta = rng.lognormal(0.5, 0.5, size=n_genes)
    gamma = rng.lognormal(-0.5, 0.5, size=n_genes)
    library = rng.lognormal(mean=0.0, sigma=0.35, size=n_cells)[:, None]
    rate = rng.gamma(shape=2.0, scale=profiles[types] * library / 2.0)
    unspliced = rng.poisson(rate / beta).astype(np.int32)
    spliced = rng.poisson(rate / gamma).astype(np.int32)
    ambiguous = rng.poisson(0.1 * rate / beta).astype(np.int32)
    var = pd.DataFrame({"gene_ids": [f"ENSG{i:011d}" for i in range(n_genes)]},
                       index=pd.Index(gene_names()[:n_genes], name=None))
    var.index = ad.utils.make_index_unique(var.index.astype(str))
    return ad.AnnData(
        sp.csr_matrix(spliced + unspliced + ambiguous),
        obs=make_obs(barcodes(rng, n_cells), types, rng),
        var=var,
        layers={"spliced": sp.csr_matrix(spliced), "unspliced": sp.csr_matrix(unspliced),
                "ambiguous": sp.csr_matrix(ambiguous)},
    )


def make_obs(obs_names, types: np.ndarray, rng: np.random.Generator) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "celltype": pd.Categorical(TYPE_NAMES[types]),
            "leiden": pd.Categorical(types.astype(str)),  # digit-only labels: they must survive the metadata join
            "batch": pd.Categorical(rng.choice(["b1", "b2"], size=types.size)),
        },
        index=pd.Index(obs_names, name=None),
    )


def main(out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(0)
    genes = gene_names()
    gene_ids = np.array([f"ENSG{i:011d}" for i in range(N_GENES)])
    peaks = peak_names()
    var_rna = pd.DataFrame({"gene_ids": gene_ids}, index=pd.Index(genes, name=None))
    var_rna.index = ad.utils.make_index_unique(var_rna.index.astype(str))
    var_atac = pd.DataFrame(index=pd.Index(peaks, name=None))

    # S1: paired RNA + ATAC, 400 cells
    n1 = 400
    bc1 = barcodes(rng, n1)
    t1 = np.sort(rng.integers(0, N_TYPES, n1))
    rna1, atac1 = rna_counts(rng, t1), atac_counts(rng, t1)
    obs1 = make_obs(bc1, t1, rng)
    ad.AnnData(rna1, obs=obs1, var=var_rna).write_h5ad(out / "rna.h5ad", compression="gzip")
    ad.AnnData(atac1, obs=obs1[["celltype", "leiden"]].copy(), var=var_atac).write_h5ad(out / "atac.h5ad", compression="gzip")

    # S1 with counts kept in layers['counts'] and log-normalised X
    lognorm = rna1.astype(np.float32).multiply(1e4 / np.asarray(rna1.sum(axis=1)).clip(min=1)).tocsr()
    lognorm.data = np.log1p(lognorm.data)
    ad.AnnData(lognorm, obs=obs1, var=var_rna, layers={"counts": rna1}).write_h5ad(
        out / "rna_layercounts.h5ad", compression="gzip"
    )
    write_10x_h5(out / "multiome" / "filtered_feature_bc_matrix.h5", bc1, gene_ids, genes, peaks, rna1, atac1)

    # S2: RNA only, 250 cells, 50 barcodes shared with S1
    n2 = 250
    bc2 = np.array(sorted(set(bc1[:50]) | set(barcodes(np.random.default_rng(1), n2 - 50))))[:n2]
    t2 = np.sort(rng.integers(0, N_TYPES, bc2.size))
    rna2 = rna_counts(rng, t2)
    ad.AnnData(rna2, obs=make_obs(bc2, t2, rng), var=var_rna).write_h5ad(out / "rna_s2.h5ad", compression="gzip")
    write_10x_mtx(out / "rna_mtx", bc2, gene_ids, genes, rna2)

    # Existing embeddings of S1 and S2 (their own generator, so the files above stay as they were)
    erng = np.random.default_rng(2)
    embeddings_of(rna1, t1, obs1, erng).write_h5ad(out / "embeddings.h5ad", compression="gzip")
    obs2 = ad.read_h5ad(out / "rna_s2.h5ad").obs
    embeddings_of(rna2, t2, obs2, erng).write_zarr(out / "embeddings_s2.zarr")

    # S2's ATAC, its cells shuffled (its own generator, so the files below stay as they were)
    arng = np.random.default_rng(3)
    atac2 = atac_counts(arng, t2)
    order2 = arng.permutation(bc2.size)
    ad.AnnData(atac2[order2], obs=obs2[["celltype", "leiden"]].iloc[order2].copy(), var=var_atac).write_h5ad(
        out / "atac_s2.h5ad", compression="gzip"
    )

    # Cell metadata: drop ~10% of S1 cells, add 3 unknown barcodes, keep all S2 cells
    keep1 = np.sort(rng.choice(n1, size=int(n1 * 0.9), replace=False))
    meta = pd.concat(
        [
            pd.DataFrame({"barcode": bc1[keep1], "sample_id": "S1", "annotation": TYPE_NAMES[t1[keep1]], "cluster": t1[keep1].astype(str)}),
            pd.DataFrame({"barcode": ["AAAAAAAAAAAAAAAA-1", "CCCCCCCCCCCCCCCC-1", "GGGGGGGGGGGGGGGG-1"], "sample_id": "S1", "annotation": "unknown", "cluster": "99"}),
            pd.DataFrame({"barcode": bc2, "sample_id": "S2", "annotation": TYPE_NAMES[t2], "cluster": t2.astype(str)}),
        ],
        ignore_index=True,
    )
    meta.to_csv(out / "metadata.csv", index=False)
    meta[meta.sample_id == "S2"].drop(columns="sample_id").to_csv(out / "metadata_S2.csv", index=False)

    # Two slices of a spatial panel, in the same coordinate frame (their own generator, so the files above stay as they
    # were)
    srng = np.random.default_rng(4)
    spatial_slice(srng, "P1", [0, 1, 2]).write_h5ad(out / "spatial.h5ad", compression="gzip")
    spatial_slice(srng, "P2", [2, 1, 0]).write_h5ad(out / "spatial_s2.h5ad", compression="gzip")

    # Spliced, unspliced and ambiguous counts of two samples (their own generator, so the files above stay as they were)
    vrng = np.random.default_rng(5)
    velocyto_sample(vrng, 300).write_h5ad(out / "velocyto.h5ad", compression="gzip")
    velocyto_sample(vrng, 200).write_h5ad(out / "velocyto_s2.h5ad", compression="gzip")

    rel = Path("tests/data")
    sheets = {
        # Each sample on its own, and both pooled into one dataset `all`
        "samplesheet_gex.csv": "id,dataset,gex\nS1,,{d}/rna.h5ad\nS2,,{d}/rna_s2.h5ad\nS1,all,{d}/rna.h5ad\nS2,all,{d}/rna_s2.h5ad\n",
        "samplesheet_atac.csv": "id,atac\nS1,{d}/atac.h5ad\n",
        "samplesheet_paired.csv": "id,gex,atac,metadata\nS1,{d}/rna.h5ad,{d}/atac.h5ad,{d}/metadata.csv\n",
        # Multiome: samples S1 (paired) and S3 (gex only, S2's RNA), dataset `both` pooling the paired S1 and S2, and
        # dataset `mixed` pooling S1 with S3, which has no ATAC
        "samplesheet_multiome.csv": (
            "id,dataset,gex,atac\n"
            "S1,,{d}/rna.h5ad,{d}/atac.h5ad\n"
            "S3,,{d}/rna_s2.h5ad,\n"
            "S1,both,{d}/rna.h5ad,{d}/atac.h5ad\n"
            "S2,both,{d}/rna_s2.h5ad,{d}/atac_s2.h5ad\n"
            "S1,mixed,{d}/rna.h5ad,{d}/atac.h5ad\n"
            "S3,mixed,{d}/rna_s2.h5ad,\n"
        ),
        "samplesheet_10x.csv": "id,gex,atac\nS1,{d}/multiome/filtered_feature_bc_matrix.h5,{d}/multiome/filtered_feature_bc_matrix.h5\nS2,{d}/rna_mtx,\n",
        "samplesheet_metadata.csv": "id,gex,metadata\nS1,{d}/rna.h5ad,\nS2,{d}/rna_s2.h5ad,{d}/metadata_S2.csv\n",
        # One object cut into one dataset per value of its `batch` column
        "samplesheet_split.csv": "id,gex,split_by\nS1,{d}/rna.h5ad,batch\n",
        # Spatial: P1 on its own (no sample column: one slice), and P1 and P2 pooled into `tissue`, one slice each
        "samplesheet_spatial.csv": "id,dataset,gex\nP1,,{d}/spatial.h5ad\nP1,tissue,{d}/spatial.h5ad\nP2,tissue,{d}/spatial_s2.h5ad\n",
        # Spliced and unspliced counts: V1 on its own, and V1 and V2 pooled into `pool`
        "samplesheet_splicing.csv": "id,dataset,gex\nV1,,{d}/velocyto.h5ad\nV1,pool,{d}/velocyto.h5ad\nV2,pool,{d}/velocyto_s2.h5ad\n",
        # Existing embeddings: S1's from an .h5ad, with its PCA's route and both runs' parameters given; S2's from a
        # .zarr, in a folder of its own
        "embeddings_gex.csv": (
            "dataset,modality,run,key,embeddings,adata,route,dir,params\n"
            "S1.gex,gex,pca,X_pca,{d}/embeddings.h5ad,{d}/rna.h5ad,gex:pca,,pca_n_comps=30;pca_scale=false\n"
            "S1.gex,gex,scvi,X_scvi,{d}/embeddings.h5ad,{d}/rna.h5ad,,,n_latent=10\n"
            "S2.gex,gex,pca,X_pca,{d}/embeddings_s2.zarr,{d}/rna_s2.h5ad,,second/S2,\n"
            "S2.gex,gex,scvi,X_scvi,{d}/embeddings_s2.zarr,{d}/rna_s2.h5ad,,second/S2,\n"
        ),
    }
    for name, text in sheets.items():
        (out / name).write_text(text.format(d=rel))
    print(f"wrote test data to {out}")


if __name__ == "__main__":
    main(Path(sys.argv[1] if len(sys.argv) > 1 else "tests/data"))
