nextflow.enable.types = true

/*
 * Cut two AnnData stores to the cell names they share, both in the first store's cell order: the outputs
 * (`<first_name>.h5ad`, `<second_name>.h5ad`) list the same cells in the same order, with the names in
 * `<prefix>.obs_names.txt` and the cell counts in `<prefix>.json`. Fails when the stores share no cell. A store that
 * already holds exactly those cells in that order is linked, not copied. No options yet (anndata_intersect_args,
 * ext.args).
 * `nnz`, the stored values of the larger store's largest matrix (from anndata/inspect), is for memory config.
 */
process ANNDATA_INTERSECT {
    tag id
    label 'process_single'
    container 'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    ext [
        prefix: { output_prefix ?: id },
        args: { anndata_intersect_args ?: '' },
    ]

    input:
    record(id: String, nnz: Long?, first: Path, second: Path, first_name: String, second_name: String,
           anndata_intersect_args: String?, output_prefix: String?)

    stage:
    stageAs first, 'first/*'
    stageAs second, 'second/*'

    output:
    record(id: id, first: file("${first_name}.h5ad"), second: file("${second_name}.h5ad"),
           obs_names: file("${task.ext.prefix}.obs_names.txt"), summary: file("${task.ext.prefix}.json"))

    topic:
    record(process: task.process, tool: 'anndata',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('anndata'))\"")) >> 'versions'

    script:
    """
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    anndata_intersect.py \\
        --first ${first} \\
        --second ${second} \\
        --first-out ${first_name}.h5ad \\
        --second-out ${second_name}.h5ad \\
        --obs-names ${task.ext.prefix}.obs_names.txt \\
        --summary ${task.ext.prefix}.json \\
        ${task.ext.args}
    """

    stub:
    """
    touch ${first_name}.h5ad ${second_name}.h5ad ${task.ext.prefix}.obs_names.txt
    echo '{"n_first": 0, "n_second": 0, "n_shared": 0, "second_reordered": false}' > ${task.ext.prefix}.json
    """
}
