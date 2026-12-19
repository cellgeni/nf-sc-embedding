#!/usr/bin/env python3
"""A two-dimensional t-SNE of an embedding, with cuML, on a GPU.

Reads obsm[--key] of a slim embedding (the first obsm entry without --key) and writes <prefix>.tsne.h5ad, a slim object
with the cell names and obsm['X_tsne'], and <prefix>.tsne.json, a summary. Only the embedding is read.

cuML's TSNE, set as cellgeni/opentsne/tsne (the CPU counterpart, with the same options and outputs) sets openTSNE:
perplexity --perplexity on each cell's 3 x perplexity nearest neighbours (found exactly, by brute force), PCA
initialisation, 250 iterations at early exaggeration 12 and then 500, FFT gradients, seeded by --seed. cuML's adaptive
mode, which retunes the perplexity, the neighbours and the learning rate for the dataset size, is off. Its learning
rate doubles after the early exaggeration: n / 12 and then n / 6, where openTSNE's goes from n / 12 to n. A dataset of
3 x perplexity cells or fewer gets the largest perplexity it allows, (n - 1) / 3, as on the CPU. cuML's t-SNE is not
fully deterministic: a seed narrows the variation between runs but does not remove it.
"""

import argparse
import importlib.metadata
import json
import logging
import platform
import sys
import time

log = logging.getLogger("tsne")

EARLY_EXAGGERATION = 12.0
EARLY_EXAGGERATION_ITER = 250
N_ITER = 500
MAX_NEIGHBORS = 1023  # cuML's limit


def versions(*packages):
    found = {"python": platform.python_version()}
    for package in packages:
        try:
            found[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            pass
    return found


def neighbourhood(n_obs, perplexity):
    """The neighbour count and perplexity openTSNE uses: 3 x perplexity neighbours, fewer on a small dataset."""
    k = min(n_obs - 1, int(3 * perplexity))
    return k, min(perplexity, k / 3)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--embedding", required=True, help="slim embedding object")
    parser.add_argument("--key", help="obsm key of the embedding (default: the first one)")
    parser.add_argument("--prefix", required=True, help="output name prefix")
    parser.add_argument("--perplexity", type=float, default=30.0)
    parser.add_argument("--seed", type=int, default=4)
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    start = time.time()

    import anndata as ad
    import numpy as np
    import pandas as pd

    source = ad.read_h5ad(args.embedding)
    key = args.key or next(iter(source.obsm.keys()), None)
    if key not in source.obsm:
        raise SystemExit(f"no obsm['{key}'] in {args.embedding}")
    values = np.ascontiguousarray(source.obsm[key], dtype=np.float32)
    if source.n_obs < 4:
        raise SystemExit(f"t-SNE needs at least 4 cells; {args.embedding} has {source.n_obs}")
    if not np.isfinite(values).all():
        raise SystemExit(f"obsm['{key}'] of {args.embedding} holds values that are not finite")
    k, perplexity = neighbourhood(source.n_obs, args.perplexity)
    if perplexity < args.perplexity:
        log.warning("%d cells: perplexity %s lowered to %.4g", source.n_obs, args.perplexity, perplexity)
    if k > MAX_NEIGHBORS:
        raise SystemExit(f"perplexity {perplexity} needs {k} neighbours per cell; cuML takes at most {MAX_NEIGHBORS}")
    log.info("t-SNE of %s (%d cells, %d dimensions), perplexity %.4g, %d neighbours", key, *values.shape,
             perplexity, k)

    from cuml.manifold import TSNE

    learning_rate = source.n_obs / EARLY_EXAGGERATION
    model = TSNE(
        n_components=2,
        perplexity=perplexity,
        n_neighbors=k,
        init="pca",
        learning_rate=learning_rate,
        learning_rate_method="none",
        early_exaggeration=EARLY_EXAGGERATION,
        exaggeration_iter=EARLY_EXAGGERATION_ITER,
        max_iter=EARLY_EXAGGERATION_ITER + N_ITER,
        method="fft",
        random_state=args.seed,
        output_type="numpy",
    )
    coords = np.asarray(model.fit_transform(values), dtype=np.float32)
    if not np.isfinite(coords).all():
        raise SystemExit("cuML's t-SNE returned values that are not finite")

    slim = ad.AnnData(obs=pd.DataFrame(index=source.obs_names), obsm={"X_tsne": coords})
    slim.write_h5ad(f"{args.prefix}.tsne.h5ad")
    summary = {
        "step": "tsne",
        "key": "X_tsne",
        "source_key": key,
        "n_obs": int(slim.n_obs),
        "params": {
            "perplexity": round(float(perplexity), 4),
            "n_neighbors": int(k),
            "initialization": "pca",
            "early_exaggeration": EARLY_EXAGGERATION,
            "early_exaggeration_iter": EARLY_EXAGGERATION_ITER,
            "n_iter": N_ITER,
            "seed": args.seed,
        },
        "requested_perplexity": args.perplexity,
        "engine": {
            "tool": "cuML",
            "neighbors": "brute force",
            "gradient": "fft",
            "learning_rate": [learning_rate, 2 * learning_rate],
        },
        "kl_divergence": float(getattr(model, "kl_divergence_", float("nan"))),
        "device": "gpu",
        "versions": versions("anndata", "cuml-cu12", "numpy"),
        "runtime_s": round(time.time() - start, 1),
    }
    with open(f"{args.prefix}.tsne.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
