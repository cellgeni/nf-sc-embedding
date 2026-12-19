nextflow.enable.types = true

/*
 * The k-nearest-neighbour graph of an embedding (obsm[embedding_key]) into a slim object, on a GPU: cell names,
 * obsp['connectivities'] and obsp['distances'], uns['neighbors']. rapids-singlecell's brute-force search, which is
 * exact, with each cell's entry for itself dropped, so the graph is the one scanpy/neighbors (the CPU module) gives.
 * Reads the embedding only. Options in rapidssinglecell_neighbors_args (per item) or ext.args (users): --n-neighbors
 * (default 15, the cell itself included), --metric (default euclidean).
 */
process RAPIDSSINGLECELL_NEIGHBORS {
    tag id
    label 'process_medium'
    label 'process_gpu'
    accelerator 1
    container 'quay.io/cellgeni/rapids-singlecell:0.18.1'

    ext [
        prefix: { output_prefix ?: id },
        args: { rapidssinglecell_neighbors_args ?: '' },
    ]

    input:
    record(id: String, embedding: Path, embedding_key: String?, rapidssinglecell_neighbors_args: String?,
           output_prefix: String?)

    stage:
    stageAs embedding, 'input/*'

    output:
    record(id: id, neighbors: file("${task.ext.prefix}.neighbors.h5ad"),
           summary: file("${task.ext.prefix}.neighbors.json"))

    topic:
    record(process: task.process, tool: 'rapids-singlecell',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('rapids-singlecell-cu12'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    rapidssinglecell_neighbors.py --embedding ${embedding} --prefix ${task.ext.prefix} \\
        ${embedding_key ? "--key ${embedding_key}" : ''} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.neighbors.h5ad
    echo '{"step": "neighbors"}' > ${task.ext.prefix}.neighbors.json
    """
}
