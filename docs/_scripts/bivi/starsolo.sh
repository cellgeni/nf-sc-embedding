#!/usr/bin/env bash
# STARsolo on one 10x Multiome sample's gene-expression reads, with the team's wrapper at its defaults (Gene, GeneFull
# and Velocyto: biVI needs Velocyto's spliced and unspliced counts; X stays Cell Ranger ARC's counts) and the ARC
# whitelist. Writes into <outdir> (the wrapper writes into its working folder). Needs 16 CPUs and 64 GB, under
# `sg cellgeni` (group quota: AGENTS.md); objects.sh runs it.
#   starsolo.sh <fastq_dir> <sample_id> <outdir>
set -euo pipefail
fastqs=$1 sample=$2 out=$3
image=/nfs/cellgeni/singularity/images/quay.io-cellgeni-starsolo-v4.4.img
mkdir -p "$out"
cd "$out"
singularity exec -B /nfs,/lustre "$image" \
    starsolo 10x "$fastqs" "$sample" --wl arc --ref /nfs/cellgeni/STAR/human/2020A/index --cpus 16
ls -l "$out" "$out"/*Solo.out* 2>/dev/null || true
