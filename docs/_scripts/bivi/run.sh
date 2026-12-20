#!/usr/bin/env bash
# The biVI page's run: writes the samplesheet of the PBMC pair's two objects (each alone and both pooled), runs the
# pipeline and copies its figures and numbers into docs/ (assets/bivi/, _data/bivi.json). <data> holds pbmc10k.h5ad
# and pbmc_sorted.h5ad (objects.sh makes them) and the pair's CellTypist labels, pbmc10k.celltypist.csv and
# pbmc_sorted.celltypist.csv (written by docs/_scripts/pbmc_pair/run.sh in its data folder). From the repository root,
# on the Sanger farm (a head job; the models train on a GPU queue, here tiger22's):
#   bsub -q normal -n 2 -M 8000 -R "select[mem>8000] rusage[mem=8000]" -o bivi.%J.out \
#       bash docs/_scripts/bivi/run.sh <data> [<outdir>] --gpu_queue tiger22-inference --costcode s4690
set -euo pipefail
data=$(realpath "$1")
out=${2:-results/bivi}
options=("${@:3}")
here=docs/_scripts/bivi
images=/nfs/cellgeni/singularity/images
for file in pbmc10k.h5ad pbmc_sorted.h5ad pbmc10k.celltypist.csv pbmc_sorted.celltypist.csv; do
    [[ -f "$data/$file" ]] || { echo "no $data/$file" >&2; exit 1; }
done
# each sample on its own (no dataset) and both pooled as pbmc_pair
{
    echo id,dataset,gex,metadata
    for dataset in "" pbmc_pair; do
        for sample in pbmc10k pbmc_sorted; do
            echo "$sample,$dataset,$data/$sample.h5ad,$data/$sample.celltypist.csv"
        done
    done
} > "$data/samplesheet.csv"
nextflow run . -profile sanger -c $here/bivi.config --input "$data/samplesheet.csv" --outdir "$out" "${options[@]}"
singularity exec -B /lustre $images/community.wave.seqera.io-library-python_pip_scanpy_anndata_pruned-a5329e1ed934ad90.img \
    python3 -I $here/collect_figures.py "$out" docs
