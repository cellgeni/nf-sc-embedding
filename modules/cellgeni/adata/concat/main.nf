nextflow.enable.types = true

/*
 * Concatenate AnnData stores along cells with adata-cli, streaming one input at a time. `keys` names the inputs, in
 * order; with `label`, they go into that obs column, unless every input already has it (then theirs is kept).
 * Options in adata_concat_args (per item) or ext.args (users): --join inner|outer (default outer), --index-unique,
 * --merge, --uns-merge. obsp and raw are not carried over.
 */
process ADATA_CONCAT {
    tag id
    label 'process_medium'
    container 'quay.io/cellgeni/adata-cli:0.17.11'

    ext [
        prefix: { output_prefix ?: id },
        args: { adata_concat_args ?: '--join outer' },
    ]

    input:
    record(id: String, meta: Record?, adatas: List<Path>, keys: List<String>, label: String?,
           adata_concat_args: String?, output_prefix: String?)

    stage:
    // Inputs often share a file name, so each gets its own directory
    stageAs adatas, 'input*/*'

    output:
    record(id: id, meta: meta, adata: file("${task.ext.prefix}.h5ad"))

    topic:
    record(process: task.process, tool: 'adata-cli', version: eval('adata --version')) >> 'versions'

    script:
    if (adatas.size() != keys.size()) {
        error("ADATA_CONCAT ${id}: ${adatas.size()} inputs but ${keys.size()} keys")
    }
    """
    LABEL=\$(${label ? "adata_concat_label.py '${label}' ${adatas.join(' ')}" : 'true'})
    adata concat ${adatas.join(' ')} -o ${task.ext.prefix}.h5ad --keys ${keys.join(',')} \$LABEL ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.h5ad
    """
}
