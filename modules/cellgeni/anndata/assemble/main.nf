nextflow.enable.types = true

/*
 * A dataset object with every run's embedding written into obsm, matched by cell name: each slim object's first obsm
 * entry becomes obsm['X_<name>'] (a name that starts with X_ is used as it is), replacing, with a warning, an entry
 * the dataset object already has. `embeddings`, `names` and `summaries` (the step summaries, optional) are in the
 * same order. The object is a copy of the dataset object, or with `--slim` its obs and obsm only. A JSON and a CSV
 * list the entries.
 */
process ANNDATA_ASSEMBLE {
    tag id
    label 'process_medium'
    container 'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    ext [
        prefix: { output_prefix ?: id },
        args: { anndata_assemble_args ?: '' },
    ]

    input:
    record(id: String, meta: Record?, adata: Path, embeddings: List<Path>, names: List<String>, summaries: List<Path>?,
           anndata_assemble_args: String?, output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs embeddings, 'embedding*/*'
    stageAs summaries, 'summary*/*'

    output:
    record(id: id, meta: meta, assembled: file("${task.ext.prefix}.h5ad"), summary: file("${task.ext.prefix}.json"),
           table: file("${task.ext.prefix}.csv"))

    topic:
    record(process: task.process, tool: 'anndata',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('anndata'))\"")) >> 'versions'

    script:
    """
    cache=\${TMPDIR:-/tmp/nxf-\$(id -u)}  # LSF sets no TMPDIR, and /tmp/numba may be another user's
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    anndata_assemble.py --adata ${adata} --embeddings ${embeddings.join(' ')} --names ${names.join(' ')} \\
        ${summaries ? "--summaries ${summaries.join(' ')}" : ''} --prefix ${task.ext.prefix} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.h5ad ${task.ext.prefix}.json ${task.ext.prefix}.csv
    """
}
