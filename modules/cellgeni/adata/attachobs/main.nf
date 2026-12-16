nextflow.enable.types = true

/*
 * Attach a cell-metadata CSV to an AnnData store's obs with adata-cli. The CSV's `barcode` column is matched to the
 * cell names, or to an obs column (--on), and cells without a row are dropped from the whole store. With a
 * `sample_id` column, only the rows of sample_id (default: id) are used, picked with duckdb. A column obs already has
 * is attached as <column>_metadata. Options in adata_attachobs_args (per item) or ext.args (users): --on COLUMN,
 * --how inner|left. Output format: ext.extension, h5ad (default) or zarr.
 */
process ADATA_ATTACHOBS {
    tag id
    label 'process_single'
    container 'quay.io/cellgeni/adata-cli:0.18.1'

    ext [
        prefix: { output_prefix ?: id },
        args: { adata_attachobs_args ?: '' },
    ]

    input:
    record(id: String, meta: Record?, adata: Path, metadata: Path, sample_id: String?, adata_attachobs_args: String?,
           output_prefix: String?)

    stage:
    stageAs adata, 'input/*'

    output:
    record(id: id, meta: meta, adata: file("${task.ext.prefix}.${task.ext.extension ?: 'h5ad'}"))

    topic:
    record(process: task.process, tool: 'adata-cli', version: eval('adata --version')) >> 'versions'
    record(process: task.process, tool: 'duckdb', version: eval("duckdb --version | cut -d' ' -f1")) >> 'versions'

    script:
    """
    adata_attachobs.sh \\
        --adata ${adata} \\
        --metadata ${metadata} \\
        --output ${task.ext.prefix}.${task.ext.extension ?: 'h5ad'} \\
        --sample-id ${sample_id ?: id} \\
        ${task.ext.args}
    """

    stub:
    def output = "${task.ext.prefix}.${task.ext.extension ?: 'h5ad'}"
    """
    ${output.endsWith('.zarr') ? "mkdir ${output}" : "touch ${output}"}
    """
}
