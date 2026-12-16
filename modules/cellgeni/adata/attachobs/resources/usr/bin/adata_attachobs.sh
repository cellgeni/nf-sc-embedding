#!/usr/bin/env bash
# Attach a cell-metadata CSV to an AnnData store's obs with adata-cli, using duckdb to pick one sample's rows.
#
#   adata_attachobs.sh --adata IN --metadata CSV --output OUT [--sample-id ID] [--on COLUMN] [--how inner|left]
#
# The CSV has a `barcode` column plus annotations. With a `sample_id` column, only the rows of --sample-id are used,
# and sample_id itself is left out. `barcode` is matched to the cell names, or to the obs column --on. An inner join
# (the default) drops the cells without a row from the whole store; a left join keeps them. A column obs already has
# is attached as <column>_metadata. adata-cli keeps obs as it is (types and order) and refuses duplicated barcodes
# and a CSV that matches no cell.
set -euo pipefail

die() { echo "Error: $*" >&2; exit 1; }
sql_str() { printf "'%s'" "${1//\'/\'\'}"; }   # SQL string literal

ADATA="" METADATA="" OUTPUT="" SAMPLE_ID="" ON="" HOW="inner"
while [[ $# -gt 0 ]]; do
    case "$1" in
        --adata) ADATA="$2"; shift 2 ;;
        --metadata) METADATA="$2"; shift 2 ;;
        --output) OUTPUT="$2"; shift 2 ;;
        --sample-id) SAMPLE_ID="$2"; shift 2 ;;
        --on) ON="$2"; shift 2 ;;
        --how) HOW="$2"; shift 2 ;;
        *) die "unknown argument: $1" ;;
    esac
done
[[ -n "$ADATA" && -n "$METADATA" && -n "$OUTPUT" ]] || die "--adata, --metadata and --output are required"
[[ "$HOW" == inner || "$HOW" == left ]] || die "--how must be inner or left, got '$HOW'"

# A shared CSV: keep the sample's rows. duckdb reads every column as text, so values reach adata-cli as written.
TABLE="$METADATA"
READ="read_csv($(sql_str "$METADATA"), header = true, all_varchar = true)"
if duckdb -noheader -list -c "SELECT column_name FROM (DESCRIBE SELECT * FROM $READ);" | grep -qx sample_id; then
    [[ -n "$SAMPLE_ID" ]] || die "the metadata has a sample_id column: give --sample-id"
    TABLE=$(mktemp -d attachobs.XXXXXX)/rows.csv
    duckdb -c "COPY (SELECT * EXCLUDE (sample_id) FROM $READ WHERE sample_id = $(sql_str "$SAMPLE_ID"))
               TO $(sql_str "$TABLE") (HEADER, DELIMITER ',');"
    [[ $(wc -l < "$TABLE") -gt 1 ]] || die "no metadata rows with sample_id '$SAMPLE_ID'"
fi

adata import dataframe "$ADATA" obs "$TABLE" -o "$OUTPUT" --merge -i barcode ${ON:+--on "$ON"} --how "$HOW" \
    --suffix _metadata
echo "Wrote $OUTPUT" >&2
