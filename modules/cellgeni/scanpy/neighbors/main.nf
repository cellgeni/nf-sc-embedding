nextflow.enable.types = true

/*
 * The k-nearest-neighbour graph of an embedding (obsm[embedding_key]) into a slim object: cell names,
 * obsp['connectivities'] and obsp['distances'], uns['neighbors']. Exact search on both engines, so they give the same
 * graph: scikit-learn on CPU, rapids-singlecell's brute force when the task has an accelerator. Reads the embedding
 * only. Options in scanpy_neighbors_args (per item) or ext.args (users): --n-neighbors (default 15, the cell itself
 * included), --metric (default euclidean).
 */
process SCANPY_NEIGHBORS {
    tag id
    label 'process_medium'
    label 'process_gpu'
    container task.accelerator ?
        'quay.io/cellgeni/rapids-singlecell:0.18.1' :
        'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    ext [
        prefix: { output_prefix ?: id },
        args: { scanpy_neighbors_args ?: '' },
    ]

    input:
    record(id: String, meta: Record?, embedding: Path, embedding_key: String?, scanpy_neighbors_args: String?,
           output_prefix: String?)

    stage:
    stageAs embedding, 'input/*'

    output:
    record(id: id, meta: meta, neighbors: file("${task.ext.prefix}.neighbors.h5ad"),
           summary: file("${task.ext.prefix}.neighbors.json"))

    topic:
    record(
        process: task.process,
        tool: task.accelerator ? 'rapids-singlecell' : 'scanpy',
        version: eval("python3 -c \"import importlib.metadata as m; print(m.version('${task.accelerator ? 'rapids-singlecell-cu12' : 'scanpy'}'))\"")
    ) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp/nxf-\$(id -u)}  # LSF sets no TMPDIR, and /tmp/numba may be another user's
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    scanpy_neighbors.py --embedding ${embedding} --prefix ${task.ext.prefix} \\
        ${embedding_key ? "--key ${embedding_key}" : ''} ${task.accelerator ? '--gpu' : ''} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.neighbors.h5ad
    echo '{"step": "neighbors"}' > ${task.ext.prefix}.neighbors.json
    """
}
