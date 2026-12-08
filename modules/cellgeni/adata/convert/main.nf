nextflow.enable.types = true

/*
 * Convert a single-cell matrix (10x .h5 including multiome, 10x mtx folder, h5ad, zarr, loom, MuData and more) to an
 * AnnData store with adata-cli, streaming from disk. Options in adata_convert_args (per item) or ext.args (users),
 * e.g. --feature-type "Gene Expression" --var-names gene_symbols --make-unique. Output format: ext.extension, h5ad
 * (default) or zarr.
 */
process ADATA_CONVERT {
    tag id
    label 'process_single'
    container 'quay.io/cellgeni/adata-cli:0.17.11'

    ext [
        prefix: { output_prefix ?: id },
        args: { adata_convert_args ?: '' },
    ]

    input:
    record(id: String, meta: Record?, source: Path, adata_convert_args: String?, output_prefix: String?)

    stage:
    stageAs source, 'input/*'

    output:
    record(id: id, meta: meta, adata: file("${task.ext.prefix}.${task.ext.extension ?: 'h5ad'}"))

    topic:
    record(process: task.process, tool: 'adata-cli', version: eval('adata --version')) >> 'versions'

    script:
    """
    adata convert ${source} -o ${task.ext.prefix}.${task.ext.extension ?: 'h5ad'} ${task.ext.args}
    """

    stub:
    def output = "${task.ext.prefix}.${task.ext.extension ?: 'h5ad'}"
    """
    ${output.endsWith('.zarr') ? "mkdir ${output}" : "touch ${output}"}
    """
}
