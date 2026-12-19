nextflow.enable.types = true

/*
 * The k-nearest-neighbour graph of an embedding (obsm[embedding_key]) into a slim object: cell names,
 * obsp['connectivities'] and obsp['distances'], uns['neighbors']. scikit-learn's exact search through scanpy, on CPU;
 * rapidssinglecell/neighbors is the GPU module, whose exact search gives the same graph. Reads the embedding only.
 * Options in scanpy_neighbors_args (per item) or ext.args (users): --n-neighbors (default 15, the cell itself
 * included), --metric (default euclidean).
 */
process SCANPY_NEIGHBORS {
    tag id
    label 'process_medium'
    container 'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    ext [
        prefix: { output_prefix ?: id },
        args: { scanpy_neighbors_args ?: '' },
    ]

    input:
    record(id: String, embedding: Path, embedding_key: String?, scanpy_neighbors_args: String?, output_prefix: String?)

    stage:
    stageAs embedding, 'input/*'

    output:
    record(id: id, neighbors: file("${task.ext.prefix}.neighbors.h5ad"),
           summary: file("${task.ext.prefix}.neighbors.json"))

    topic:
    record(process: task.process, tool: 'scanpy',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('scanpy'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    scanpy_neighbors.py --embedding ${embedding} --prefix ${task.ext.prefix} \\
        ${embedding_key ? "--key ${embedding_key}" : ''} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.neighbors.h5ad
    echo '{"step": "neighbors"}' > ${task.ext.prefix}.neighbors.json
    """
}
