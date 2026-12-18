#!/usr/bin/env bash
# Uploads the test data files in tests/data (those git ignores: everything make_test_data.py writes except the sheets)
# to a new version in iRODS, checks every checksum, and writes tests/data/irods.csv. Run from the repository root, logged
# in to iRODS as an account that may write to /archive/cellgeni/tests (cellgeni-su):
#
#   tests/scripts/upload_test_data.sh v2
#
# It runs from any account's checkout (git is told the checkout is safe, and the manifest is left readable to all).
# A version is uploaded once and never changed. Regenerated data goes to the next version, and the new manifest, the
# --irods_root default in tests/fetch_data.nf and the snapshots that change with the data are committed together.
set -euo pipefail

version=${1:?usage: tests/scripts/upload_test_data.sh <version, e.g. v2>}
root=/archive/cellgeni/tests/nf-sc-embedding/$version
if ils "$root" > /dev/null 2>&1; then
    echo "$root exists, and a published version never changes: pick the next one" >&2
    exit 1
fi

cd tests/data
# the uploading account does not own the checkout, which git refuses ("dubious ownership") without safe.directory
mapfile -t files < <(git -c safe.directory='*' ls-files --others --ignored --exclude-standard . | sort)
[[ ${#files[@]} -gt 0 ]] || { echo "no data files in tests/data: run make_test_data.py first" >&2; exit 1; }

imkdir -p "$root"
manifest=$(mktemp irods.csv.XXXXXX)
trap 'rm -f "$manifest"' EXIT
echo "path,md5" > "$manifest"
for f in "${files[@]}"; do
    [[ "$(dirname "$f")" == . ]] || imkdir -p "$root/$(dirname "$f")"
    iput -K "$f" "$root/$f"
    local_md5=$(md5sum "$f" | awk '{print $1}')
    irods_md5=$(ichksum "$root/$f" | awk '{print $NF}')
    if [[ "$local_md5" != "$irods_md5" ]]; then
        echo "checksum mismatch for $f: local $local_md5, iRODS $irods_md5" >&2
        exit 1
    fi
    echo "$f,$local_md5" >> "$manifest"
done
# -f: mv asks before replacing a file the account cannot write (another account's irods.csv)
chmod 644 "$manifest"
mv -f "$manifest" irods.csv
echo "uploaded ${#files[@]} files to $root and wrote tests/data/irods.csv"
