#!/usr/bin/env bash
# Runs pytest in a module's container image: tests/scripts/pytest_in.sh <image> [--nv] <pytest arguments>. The images
# have no pytest, so a pip --target copy of it goes on PYTHONPATH: pytest is pure Python, so one copy, installed with
# the scanpy image's pip (Python 3.12; the rapids-singlecell image has none), serves them all, the scanpy 1.13 image's
# Python 3.13 too. Run from the repository root.
set -euo pipefail

image=${1:?usage: tests/scripts/pytest_in.sh <image> [--nv] <pytest arguments>}
shift
gpu=()
if [[ "${1:-}" == --nv ]]; then
    gpu=(--nv)
    shift
fi

scratch=$PWD/.nf-test-shards/pytest
lib=$scratch/lib
installer=/nfs/cellgeni/singularity/images/community.wave.seqera.io-library-python_pip_scanpy_anndata_pruned-a5329e1ed934ad90.img
mkdir -p "$scratch/tmp"
# one job installs it while the others wait
(
    flock 9
    if [[ ! -d "$lib/pytest" ]]; then
        singularity exec -B /lustre,/nfs "$installer" \
            python -m pip install --quiet --no-cache-dir --target "$lib" pytest==9.2.0
    fi
) 9> "$scratch/install.lock"

singularity exec "${gpu[@]}" -B /lustre,/nfs \
    --env "PYTHONPATH=$lib,PYTHONNOUSERSITE=1,NUMBA_CACHE_DIR=$scratch/tmp/numba,MPLCONFIGDIR=$scratch/tmp/matplotlib" \
    "$image" python -m pytest -p no:cacheprovider -rs "$@"
