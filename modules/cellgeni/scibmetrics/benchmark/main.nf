nextflow.enable.types = true

/*
 * scib-metrics scores of one embedding against a dataset's batch and label columns, matched by cell name; with a
 * baseline (an unintegrated embedding of the same cells), pcr_comparison too, in a pass of its own. Only the cells
 * with a label are scored: all in one batch, they get the bio-conservation metrics only; when no cell has a label,
 * every cell gets the label-free ones (iLISI, kBET over all cells, pcr_comparison). One image serves both engines:
 * `engine` gpu gives the task an accelerator and runs jax on the GPU, failing rather than falling back to the CPU;
 * cpu or null runs on the CPU. Options in scibmetrics_benchmark_args (per item) or ext.args (users): --batch-key,
 * --label-key (both required), --fraction (stratified subsample), --seed, --neighbors pynndescent|jax, --n-jobs.
 */
process SCIBMETRICS_BENCHMARK {
    tag id
    label 'process_high'
    label 'process_gpu'
    accelerator(engine == 'gpu' ? 1 : null)
    container 'community.wave.seqera.io/library/python_pip_scib-metrics_jaxcuda12_pruned:76f04a4c8c409e92'

    ext [
        prefix: { output_prefix ?: id },
        args: { scibmetrics_benchmark_args ?: '' },
    ]

    input:
    record(id: String, engine: String?, adata: Path, embedding: Path, embedding_key: String?, baseline: Path?,
           baseline_key: String?, name: String, scibmetrics_benchmark_args: String?, output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs embedding, 'embedding/*'
    stageAs baseline, 'baseline/*'

    output:
    record(id: id, scores: file("${task.ext.prefix}.scib.csv"), summary: file("${task.ext.prefix}.scib.json"))

    topic:
    record(process: task.process, tool: 'scib-metrics',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('scib-metrics'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    scibmetrics_benchmark.py --adata ${adata} --embedding ${embedding} --name '${name}' --prefix ${task.ext.prefix} \\
        ${embedding_key ? "--key ${embedding_key}" : ''} \\
        ${baseline ? "--baseline ${baseline}" : ''} ${baseline_key ? "--baseline-key ${baseline_key}" : ''} \\
        --n-jobs ${task.cpus} ${engine == 'gpu' ? '--gpu' : ''} ${task.ext.args}
    """

    stub:
    """
    printf 'run,metric,type,value\\n${name},Silhouette label,Bio conservation,0.5\\n' > ${task.ext.prefix}.scib.csv
    echo '{"run": "${name}", "cells_sha256": "stub"}' > ${task.ext.prefix}.scib.json
    """
}
