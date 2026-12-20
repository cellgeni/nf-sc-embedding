#!/usr/bin/env bash
# One of the biVI page's objects, from 10x Genomics' public FASTQ tarball of a multiome PBMC sample to an .h5ad with
# Cell Ranger ARC's gene-expression counts in X and STARsolo's Velocyto counts in layers:
#   1. tar_members.py lists the tarball's members, reading only their headers;
#   2. fetch_gex.sh downloads the gene-expression R1 and R2 files alone, by HTTP range requests;
#   3. starsolo.sh runs STARsolo (Gene, GeneFull and Velocyto) with the ARC whitelist and the 2020-A index;
#   4. build_object.py puts Velocyto's spliced, unspliced and ambiguous counts of Cell Ranger's filtered cells and
#      genes into the layers of its counts object.
# <h5> is the sample's Cell Ranger ARC filtered_feature_bc_matrix.h5 (docs/_scripts/pbmc_pair/run.sh names both).
# From the repository root, on the Sanger farm, under `sg cellgeni` (group quota: AGENTS.md):
#   bsub -q normal -n 16 -M 64000 -R "select[mem>64000] rusage[mem=64000] span[hosts=1]" -o objects.%J.out \
#       sg cellgeni -c "bash docs/_scripts/bivi/objects.sh <pbmc10k|pbmc_sorted> <h5> <work> <out.h5ad>"
set -euo pipefail
sample=$1 h5=$(realpath "$2") work=$3 out=$4
here=$(dirname "$(realpath "$0")")
images=/nfs/cellgeni/singularity/images
base=https://s3-us-west-2.amazonaws.com/10x.files/samples/cell-arc/2.0.0
case $sample in
    pbmc10k) name=10k_PBMC_Multiome_nextgem_Chromium_X prefix=10k_PBMC_Multiome_nextgem_Chromium_X_gex ;;
    pbmc_sorted) name=pbmc_granulocyte_sorted_10k prefix=pbmc_granulocyte_sorted_10k ;;
    *) echo "unknown sample $sample: pbmc10k or pbmc_sorted" >&2; exit 1 ;;
esac
url=$base/$name/${name}_fastqs.tar
mkdir -p "$work"
work=$(realpath "$work")
[[ -s $work/members.tsv ]] || python3 -I "$here/tar_members.py" "$url" > "$work/members.tsv"
bash "$here/fetch_gex.sh" "$work/members.tsv" "$url" "$work/fastqs"
bash "$here/starsolo.sh" "$work/fastqs" "$prefix" "$work/starsolo"
singularity exec -B /lustre,/nfs --env PYTHONNOUSERSITE=1 \
    $images/community.wave.seqera.io-library-python_pip_scanpy_anndata_pruned-a5329e1ed934ad90.img \
    python3 -I "$here/build_object.py" "$h5" "$work/starsolo/$prefix/output/Velocyto/raw" "$out"
