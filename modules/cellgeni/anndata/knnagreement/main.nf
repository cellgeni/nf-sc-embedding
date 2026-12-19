nextflow.enable.types = true

/*
 * Agreement between the kNN graphs of a folder's runs: for each pair, the mean fraction of a cell's neighbours the
 * two graphs share. It needs no labels and no batches. Writes a table (a run column, then a column per run, in name
 * order), its heatmap and a summary. `graphs` are slim objects with obsp['distances'] (scanpy/neighbors' output),
 * `names` their run names in the same order; every graph must hold the same cells. Options in
 * anndata_knnagreement_args (per item) or ext.args (users): none yet.
 */
process ANNDATA_KNNAGREEMENT {
    tag id
    label 'process_single'
    container 'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    ext [
        prefix: { output_prefix ?: id },
        args: { anndata_knnagreement_args ?: '' },
    ]

    input:
    record(id: String, graphs: List<Path>, names: List<String>, anndata_knnagreement_args: String?,
           output_prefix: String?)

    stage:
    // runs that share an embedding task share its graph file, so each graph gets its own directory
    stageAs graphs, 'graph*/*'

    output:
    record(id: id, table: file("${task.ext.prefix}.knn_agreement.csv"),
           figure: file("${task.ext.prefix}.knn_agreement.svg"), summary: file("${task.ext.prefix}.knn_agreement.json"))

    topic:
    record(process: task.process, tool: 'anndata',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('anndata'))\"")) >> 'versions'

    script:
    """
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    anndata_knnagreement.py --graphs ${graphs.join(' ')} --names ${names.collect { n -> "'${n}'" }.join(' ')} \\
        --prefix ${task.ext.prefix} ${task.ext.args}
    """

    stub:
    """
    printf 'run,${names.toSorted().join(',')}\\n' > ${task.ext.prefix}.knn_agreement.csv
    touch ${task.ext.prefix}.knn_agreement.svg
    echo '{"step": "knn_agreement", "n_runs": ${names.size()}}' > ${task.ext.prefix}.knn_agreement.json
    """
}
