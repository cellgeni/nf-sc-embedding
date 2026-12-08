nextflow.enable.types = true

/*
 * Attach cell metadata to an AnnData store's obs and/or make its barcodes unique per sample, with adata-cli and
 * duckdb. Options in adata_attachobs_args (per item) or ext.args (users): --barcode-column, --join inner|left,
 * --delimiter, --sample-column, --allow-dtype-change. Output format: ext.extension, h5ad (default) or zarr.
 */
process ADATA_ATTACHOBS {
    tag id
    label 'process_single'
    container 'quay.io/cellgeni/adata-cli:0.17.11'

    ext [
        prefix: { output_prefix ?: id },
        args: { adata_attachobs_args ?: '' },
    ]

    input:
    record(id: String, meta: Record?, adata: Path, metadata: Path?, sample_id: String?,
           adata_attachobs_args: String?, output_prefix: String?)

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
        --output ${task.ext.prefix}.${task.ext.extension ?: 'h5ad'} \\
        --sample-id ${sample_id ?: id} \\
        ${metadata ? "--metadata ${metadata}" : ''} \\
        ${task.ext.args}
    """

    stub:
    def output = "${task.ext.prefix}.${task.ext.extension ?: 'h5ad'}"
    """
    ${output.endsWith('.zarr') ? "mkdir ${output}" : "touch ${output}"}
    """
}
