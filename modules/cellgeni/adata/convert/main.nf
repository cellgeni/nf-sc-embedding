nextflow.enable.types = true

/*
 * Convert a single-cell matrix (10x .h5 including multiome, 10x mtx folder, h5ad, zarr, loom, MuData and more) with
 * adata-cli, streaming from disk. `to` is the output format, as adata-cli's --to: h5ad (the default), zarr, mudata,
 * 10x-h5, loom or 10x-mtx (a folder). Options in adata_convert_args (per item) or ext.args (users), e.g.
 * --feature-type "Gene Expression", or --key S1 --index-unique _ --label sample to rename the cells of sample S1.
 */
process ADATA_CONVERT {
    tag id
    label 'process_single'
    container 'quay.io/cellgeni/adata-cli:0.18.1'

    ext [
        prefix: { output_prefix ?: id },
        args: { adata_convert_args ?: '' },
    ]

    input:
    record(id: String, meta: Record?, source: Path, to: String?, adata_convert_args: String?, output_prefix: String?)

    stage:
    stageAs source, 'input/*'

    output:
    record(id: id, meta: meta, adata: file(convertedName(task.ext.prefix, to)))

    topic:
    record(process: task.process, tool: 'adata-cli', version: eval('adata --version')) >> 'versions'

    script:
    """
    adata convert ${source} -o ${convertedName(task.ext.prefix, to)} --to ${to ?: 'h5ad'} ${task.ext.args}
    """

    stub:
    def output = convertedName(task.ext.prefix, to)
    """
    ${to in ['zarr', '10x-mtx'] ? "mkdir ${output}" : "touch ${output}"}
    """
}

// The output adata-cli writes for a format: <prefix>.<extension>, or the folder <prefix> for 10x-mtx
//   convertedName('S1.rna', null)       -> 'S1.rna.h5ad'
//   convertedName('S1.rna', 'mudata')   -> 'S1.rna.h5mu'
//   convertedName('S1.rna', '10x-mtx')  -> 'S1.rna'
def convertedName(prefix: String, to: String?) -> String {
    def extensions = [h5ad: '.h5ad', zarr: '.zarr', mudata: '.h5mu', '10x-h5': '.h5', loom: '.loom', '10x-mtx': '']
    def format = to ?: 'h5ad'
    if (!extensions.containsKey(format)) {
        error("ADATA_CONVERT: unknown format '${format}': choose ${extensions.keySet().join(', ')}")
    }
    return "${prefix}${extensions[format]}"
}
