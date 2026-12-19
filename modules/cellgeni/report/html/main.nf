nextflow.enable.types = true

/*
 * A self-contained HTML report of a results folder: what each run stands for, and per folder its comparison figures
 * (and figures on the cells' coordinates), its scib-metrics table and figure and the kNN agreement of its runs, all
 * embedded. `files` are the figures and tables; `manifest` (TSV lines: unit, folder, kind, name, position in `files`,
 * -1 for a folder's own line) says what each is; `runs` is runs.csv's text. Standard library Python only. Options in
 * report_html_args (per item) or ext.args (users): --title, --version.
 */
process REPORT_HTML {
    tag id
    label 'process_single'
    container 'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    ext [
        prefix: { output_prefix ?: id },
        args: { report_html_args ?: '' },
    ]

    input:
    record(id: String, files: List<Path>, manifest: String, runs: String?, report_html_args: String?,
           output_prefix: String?)

    stage:
    // folders' figures share names (celltype.png), so each file gets its own directory
    stageAs files, 'file*/*'

    output:
    record(id: id, report: file("${task.ext.prefix}.html"))

    script:
    """
    cat > manifest.tsv <<'NF_MANIFEST'
${manifest}
NF_MANIFEST
    cat > runs.csv <<'NF_RUNS'
${runs ?: ''}
NF_RUNS
    export PYTHONNOUSERSITE=1
    report_html.py --manifest manifest.tsv --runs runs.csv --prefix ${task.ext.prefix} ${task.ext.args} \\
        --files ${files.join(' ')}
    """

    stub:
    """
    echo '<!doctype html><title>stub</title>' > ${task.ext.prefix}.html
    """
}
