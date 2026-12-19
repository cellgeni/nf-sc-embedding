#!/usr/bin/env bash
# The PBMC pair run behind the batch-correction pages: downloads the second dataset, labels both with CellTypist,
# runs the pipeline and copies its figures and numbers into docs/ (assets/pbmc_pair/, _data/pbmc_pair.json). From the
# repository root, on the Sanger farm (a head job; the GPU runs need a GPU queue):
#   bsub -q normal -n 2 -M 8000 -R "select[mem>8000] rusage[mem=8000]" -o pbmc_pair.%J.out \
#       bash docs/_scripts/pbmc_pair/run.sh <data folder> [<outdir>] [<nextflow options>]
set -euo pipefail
data=$(realpath "$1")
out=${2:-results/pbmc_pair}
options=("${@:3}")
here=docs/_scripts/pbmc_pair
images=/nfs/cellgeni/singularity/images
pbmc10k=/lustre/scratch127/cellgen/cellgeni/tickets/tic-4307/data/pbmc10k/filtered_feature_bc_matrix.h5
sorted=$data/pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5
mkdir -p "$data"
[[ -f "$sorted" ]] || curl -sS -o "$sorted" \
    https://cf.10xgenomics.com/samples/cell-arc/2.0.0/pbmc_granulocyte_sorted_10k/pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5
export CELLTYPIST_FOLDER=$data/celltypist
for pair in "pbmc10k $pbmc10k" "pbmc_sorted $sorted"; do
    read -r name h5 <<< "$pair"
    if [[ ! -f "$data/$name.celltypist.csv" ]]; then
        singularity exec -B /lustre,/nfs --env CELLTYPIST_FOLDER="$CELLTYPIST_FOLDER",PYTHONNOUSERSITE=1 \
            $images/quay.io-cellgeni-celltypist-1.6.3.img python3 -I $here/label.py "$name" "$h5" "$data/$name.celltypist.csv"
    fi
done
printf 'id,dataset,gex,metadata\npbmc10k,pbmc_pair,%s,%s\npbmc_sorted,pbmc_pair,%s,%s\n' \
    "$pbmc10k" "$data/pbmc10k.celltypist.csv" "$sorted" "$data/pbmc_sorted.celltypist.csv" > "$data/samplesheet.csv"
nextflow run . -profile sanger -c $here/pbmc_pair.config --input "$data/samplesheet.csv" --outdir "$out" "${options[@]}"
singularity exec -B /lustre $images/community.wave.seqera.io-library-python_pip_scanpy_anndata_pruned-a5329e1ed934ad90.img \
    python3 -I $here/collect_figures.py "$out" docs
