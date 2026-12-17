#!/usr/bin/env python3
"""One object per dataset: a copy of the dataset object with every run's embedding (and UMAP) in obsm.

--embeddings and --names are in the same order; each slim object's first obsm entry is written as
obsm['X_<name>'] (a name that starts with X_, such as X_umap_<run>, is used as it is). An obsm entry the dataset
object already has under that name is replaced, with a warning. Slim objects are matched to the dataset by cell name:
one that holds cells the dataset lacks is refused, and cells it lacks are NaN.
"""

import argparse
import logging
import re
import sys

log = logging.getLogger("assemble")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adata", required=True, help="dataset object (.h5ad)")
    parser.add_argument("--embeddings", required=True, nargs="+", help="slim objects")
    parser.add_argument("--names", required=True, nargs="+", help="obsm names, in the order of --embeddings")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    if len(args.embeddings) != len(args.names):
        raise SystemExit(f"{len(args.embeddings)} objects but {len(args.names)} names")

    import anndata as ad
    import numpy as np

    adata = ad.read_h5ad(args.adata)
    for path, name in zip(args.embeddings, args.names):
        slim = ad.read_h5ad(path)
        key = next(iter(slim.obsm.keys()))
        extra = slim.obs_names.difference(adata.obs_names)
        if len(extra):
            raise SystemExit(f"{name}: {len(extra)} cells are not in the dataset (e.g. {extra[0]})")
        values = np.full((adata.n_obs, slim.obsm[key].shape[1]), np.nan, dtype=np.float32)
        values[adata.obs_names.get_indexer(slim.obs_names)] = np.asarray(slim.obsm[key], dtype=np.float32)
        target = name if name.startswith("X_") else f"X_{re.sub(r'[^A-Za-z0-9_.+-]', '_', name)}"
        if target in adata.obsm:
            log.warning("obsm['%s'] is already in the dataset object: replaced by %s", target, path)
        adata.obsm[target] = values
        log.info("obsm['%s'] from %s", target, path)
    adata.write_h5ad(f"{args.prefix}.h5ad")
    return 0


if __name__ == "__main__":
    sys.exit(main())
