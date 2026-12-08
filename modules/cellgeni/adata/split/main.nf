nextflow.enable.types = true

/*
 * Split an AnnData store into one store per value of an obs column with adata-cli: `<prefix>/<value>.h5ad`, the
 * values sanitised for use as file names, and `<prefix>/manifest.csv`. Rows with a missing value go to `NA`. Options
 * in adata_split_args (per item) or ext.args (users), e.g. --min-size 50.
 */
process ADATA_SPLIT {
    tag id
    label 'process_medium'
    container 'quay.io/cellgeni/adata-cli:0.17.11'

    ext [
        prefix: { output_prefix ?: id },
        args: { adata_split_args ?: '' },
    ]

    input:
    record(id: String, meta: Record?, adata: Path, split_by: String, adata_split_args: String?,
           output_prefix: String?)

    stage:
    stageAs adata, 'input/*'

    output:
    record(id: id, meta: meta, parts: files("${task.ext.prefix}/*.h5ad"), manifest: file("${task.ext.prefix}/*.csv"))

    topic:
    record(process: task.process, tool: 'adata-cli', version: eval('adata --version')) >> 'versions'

    script:
    """
    adata split ${adata} --by '${split_by}' -o ${task.ext.prefix} --suffix .h5ad ${task.ext.args}
    """

    stub:
    """
    mkdir ${task.ext.prefix}
    touch ${task.ext.prefix}/A.h5ad ${task.ext.prefix}/B.h5ad
    printf 'label,path\\nA,A.h5ad\\nB,B.h5ad\\n' > ${task.ext.prefix}/manifest.csv
    """
}
