#!/usr/bin/env python3
"""Weighted nearest neighbours (WNN): one kNN graph of the cells from two embeddings of them, one per modality
(normally a PCA of the RNA and an LSI of the ATAC), weighting each modality per cell by how well it predicts the
cell's neighbourhood (muon's pp.neighbors, after Hao et al. 2021), on CPU.

--gex and --atac are slim objects (cell names and obsm), --gex-key and --atac-key their embeddings (default: each
one's first obsm entry). The two must hold the same cells, in any order: the output follows --gex's. Each embedding
is scaled to unit length per cell (Seurat's l2.norm, muon's pp.l2norm), then each modality's own kNN graph is exact
(--n-neighbors neighbours, scikit-learn); muon finds each cell's multimodal neighbours among both modalities' 200
nearest candidates (NN-descent) and builds the WNN graph with --n-neighbors neighbours.

A graph is not an embedding, so the step also embeds it: the first --n-comps nontrivial eigenvectors of the WNN
graph's normalised Laplacian (scikit-learn's spectral_embedding, seeded by --seed), which the pipeline scores and
publishes as the run's embedding, while its kNN graph and UMAP come from the WNN graph itself.

Writes <prefix>.wnn.h5ad, a slim embedding: the cell names and obsm['X_wnn'] (float32, --n-comps columns), with each
cell's modality weights in obs (gex_weight, atac_weight); <prefix>.wnn.neighbors.h5ad, the WNN graph: the cell names,
obsp connectivities and distances and uns['neighbors'], as the neighbors modules write; and <prefix>.wnn.json, a
summary.
"""

import argparse
import importlib.metadata
import json
import logging
import platform
import sys
import time

log = logging.getLogger("wnn")


def read_embedding(path, key):
    """Cell names, the obsm key and obsm[key] (the first obsm entry without a key) of a slim object."""
    import anndata as ad
    import numpy as np

    slim = ad.read_h5ad(path)
    if not slim.obsm:
        raise SystemExit(f"{path} has no obsm entry")
    key = key or next(iter(slim.obsm))
    if key not in slim.obsm:
        raise SystemExit(f"no obsm entry {key} in {path} (it has {', '.join(slim.obsm)})")
    if slim.obs_names.has_duplicates:
        raise SystemExit(f"{path} has duplicate cell names")
    return slim.obs_names, key, np.asarray(slim.obsm[key], dtype=np.float32)


def unit_rows(values):
    """Each row scaled to unit L2 norm (a row of zeros stays zero), as Seurat's FindMultiModalNeighbors does by default."""
    import numpy as np

    norms = np.linalg.norm(values, axis=1, keepdims=True)
    return np.divide(values, norms, out=np.zeros_like(values), where=norms > 0)


def modality(names, values, n_neighbors, seed):
    """An AnnData of one modality's embedding with its exact kNN graph, as muon's WNN reads it."""
    import anndata as ad
    import pandas as pd
    import scanpy as sc

    adata = ad.AnnData(obs=pd.DataFrame(index=names), obsm={"X_emb": values})
    sc.pp.neighbors(adata, n_neighbors=n_neighbors, use_rep="X_emb", transformer="sklearn", random_state=seed)
    return adata


def no_diagonal(matrix):
    """A sparse graph as float32 CSR without its diagonal."""
    import numpy as np
    import scipy.sparse as sp

    matrix = sp.csr_matrix(matrix, dtype=np.float32)
    matrix.setdiag(0)
    matrix.eliminate_zeros()
    return matrix


def versions(*packages):
    found = {"python": platform.python_version()}
    for package in packages:
        try:
            found[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            pass
    return found


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--gex", required=True, help="slim object with the RNA embedding")
    parser.add_argument("--gex-key", help="obsm key of the RNA embedding (default: its first entry)")
    parser.add_argument("--atac", required=True, help="slim object with the ATAC embedding")
    parser.add_argument("--atac-key", help="obsm key of the ATAC embedding (default: its first entry)")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--n-neighbors", type=int, default=15, help="neighbours per cell, per modality and in WNN")
    parser.add_argument("--n-comps", type=int, default=30, help="dimensions of the WNN graph's spectral embedding")
    parser.add_argument("--seed", type=int, default=4)
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    start = time.time()

    import anndata as ad
    import numpy as np
    import pandas as pd

    names, gex_key, gex = read_embedding(args.gex, args.gex_key)
    atac_names, atac_key, atac = read_embedding(args.atac, args.atac_key)
    if len(atac_names) != len(names) or not atac_names.isin(names).all():
        raise SystemExit(f"the two embeddings hold different cells ({len(names)} and {len(atac_names)}, "
                         f"{int(atac_names.isin(names).sum())} shared): WNN needs the same cells in both")
    atac = atac[pd.Index(atac_names).get_indexer(names)]
    if args.n_neighbors >= len(names):
        raise SystemExit(f"--n-neighbors {args.n_neighbors} needs more than {len(names)} cells")
    log.info("WNN of %s (%d dimensions) and %s (%d dimensions) on %d cells, %d neighbours", gex_key, gex.shape[1],
             atac_key, atac.shape[1], len(names), args.n_neighbors)

    import mudata as md
    import muon as mu

    mdata = md.MuData({"gex": modality(names, unit_rows(gex), args.n_neighbors, args.seed),
                       "atac": modality(names, unit_rows(atac), args.n_neighbors, args.seed)})
    mu.pp.neighbors(mdata, n_neighbors=args.n_neighbors, key_added="wnn", random_state=args.seed)
    # muon keeps each cell as its own neighbour; the neighbors modules drop the diagonal from both matrices
    connectivities, distances = (no_diagonal(mdata.obsp[f"wnn_{m}"]) for m in ("connectivities", "distances"))
    weights = {m: np.asarray(mdata.obs[f"{m}:mod_weight"], dtype=np.float32) for m in ("gex", "atac")}

    from sklearn.manifold import spectral_embedding

    n_comps = min(args.n_comps, len(names) - 2)
    embedding = spectral_embedding(connectivities.astype(np.float64), n_components=n_comps, random_state=args.seed,
                                   drop_first=True).astype(np.float32)
    obs = pd.DataFrame({"gex_weight": weights["gex"], "atac_weight": weights["atac"]}, index=names)
    ad.AnnData(obs=obs, obsm={"X_wnn": embedding}).write_h5ad(f"{args.prefix}.wnn.h5ad")
    graph = ad.AnnData(obs=pd.DataFrame(index=names),
                       obsp={"connectivities": connectivities, "distances": distances},
                       uns={"neighbors": {"connectivities_key": "connectivities", "distances_key": "distances",
                                          "params": {"n_neighbors": args.n_neighbors, "method": "wnn",
                                                     "random_state": args.seed}}})
    graph.write_h5ad(f"{args.prefix}.wnn.neighbors.h5ad")

    summary = {
        "step": "wnn",
        "key": "X_wnn",
        "input_keys": {"gex": gex_key, "atac": atac_key},
        "n_obs": len(names),
        "n_dims": int(embedding.shape[1]),
        "n_neighbors": args.n_neighbors,
        "edges": int(connectivities.nnz),
        "mean_weight": {m: round(float(w.mean()), 4) for m, w in weights.items()},
        "finite": bool(np.isfinite(embedding).all()),
        "params": {"n_neighbors": args.n_neighbors, "n_comps": args.n_comps, "seed": args.seed},
        "device": "cpu",
        "versions": versions("anndata", "mudata", "muon", "scanpy", "scikit-learn"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.wnn.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
