#!/usr/bin/env bash
# Fetches a 10x FASTQ tarball's gene-expression R1 and R2 files by HTTP range requests, without the rest of the tarball.
# <listing> is tar_members.py's output for <url> (data offset, size, type, name). Four files at a time; each is written
# as .part and renamed once its size matches the tar header. Run under `sg cellgeni` (group quota: AGENTS.md).
#   fetch_gex.sh <listing> <url> <outdir>
set -euo pipefail
listing=$1 url=$2 out=$3
mkdir -p "$out"
fetch() {
    local offset=$1 size=$2 name=$3 url=$4 out=$5
    local file=$out/$(basename "$name")
    if [[ -f $file && $(stat -c %s "$file") == "$size" ]]; then echo "have $file"; return; fi
    curl -sS --fail --retry 5 --retry-delay 30 -r "$offset-$((offset + size - 1))" -o "$file.part" "$url"
    [[ $(stat -c %s "$file.part") == "$size" ]] || { echo "size mismatch: $file.part" >&2; return 1; }
    mv "$file.part" "$file"
    echo "fetched $file ($size bytes)"
}
export -f fetch
# Gene-expression files are named *_gex_* (10k_PBMC_Multiome_nextgem_Chromium_X) or sit in a gex/ folder
# (pbmc_granulocyte_sorted_10k). Without a match, stop: GNU xargs runs its command once on empty input (-r stops that)
# and curl ignores the empty range, fetching the whole tarball.
members=$(awk -F'\t' '$3 == "0" && ($4 ~ /_gex_/ || $4 ~ /(^|\/)gex\//) && $4 ~ /_R[12]_001\.fastq\.gz$/ {print $1, $2, $4}' "$listing")
[[ -n $members ]] || { echo "no gene-expression R1/R2 member in $listing" >&2; exit 1; }
echo "$members"
echo "$members" | xargs -r -P 4 -L 1 bash -c 'fetch "$0" "$1" "$2" "'"$url"'" "'"$out"'"'
ls -l "$out"
