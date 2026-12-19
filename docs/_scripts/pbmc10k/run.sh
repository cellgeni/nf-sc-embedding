#!/usr/bin/env bash
# The PBMC10K run behind the method pages, then its figures and numbers copied into docs/ (assets/pbmc10k/ and
# _data/pbmc10k.json). From the repository root, on the Sanger farm (a head job: the run takes about an hour):
#   bsub -q normal -n 2 -M 8000 -R "select[mem>8000] rusage[mem=8000]" -o pbmc10k.%J.out \
#       bash docs/_scripts/pbmc10k/run.sh [<outdir>] [<nextflow options>]
# The generative models need a GPU queue: --gpu_queue cub22-inference --costcode s4690, for example.
set -euo pipefail
out=${1:-results/pbmc10k}
nextflow run . -profile sanger -c docs/_scripts/pbmc10k/pbmc10k.config --outdir "$out" "${@:2}"
singularity exec -B /lustre /nfs/cellgeni/singularity/images/community.wave.seqera.io-library-python_pip_scanpy_anndata_pruned-a5329e1ed934ad90.img \
    python3 -I docs/_scripts/pbmc10k/collect_figures.py "$out" docs
