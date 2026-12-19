nextflow.enable.types = true

/*
 * The scib-metrics table of one dataset from its runs' scores: a CSV with every metric and the unscaled aggregates
 * (Bio conservation, Batch correction, Total = 0.6 x Bio + 0.4 x Batch), and scib-metrics' results-table figure.
 * `names`, in the order of `scores` and `summaries`, names each file's row; a file scored once for several runs is
 * given once per run. Without it, each file's own run column names its row. A metric a run lacks is left empty, and
 * so is an aggregate with no metric (no Total without labels). Fails when runs were scored on different cells.
 */
process SCIBMETRICS_COLLECT {
    tag id
    label 'process_single'
    container 'community.wave.seqera.io/library/python_pip_scib-metrics_jaxcuda12_pruned:76f04a4c8c409e92'

    ext [
        prefix: { output_prefix ?: id },
        args: { scibmetrics_collect_args ?: '' },
    ]

    input:
    record(id: String, scores: List<Path>, summaries: List<Path>, names: List<String>?,
           scibmetrics_collect_args: String?, output_prefix: String?)

    stage:
    stageAs scores, 'scores*/*'
    stageAs summaries, 'summaries*/*'

    output:
    record(id: id, table: file("${task.ext.prefix}.scib.csv"), figure: file("${task.ext.prefix}.scib.svg"))

    topic:
    record(process: task.process, tool: 'scib-metrics',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('scib-metrics'))\"")) >> 'versions'

    script:
    """
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    export JAX_PLATFORMS=cpu
    scibmetrics_collect.py --scores ${scores.join(' ')} --summaries ${summaries.join(' ')} \\
        ${names ? "--names ${names.join(' ')}" : ''} --prefix ${task.ext.prefix} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.scib.csv ${task.ext.prefix}.scib.svg
    """
}
