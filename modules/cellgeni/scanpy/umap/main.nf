nextflow.enable.types = true

/*
 * UMAP of an embedding (obsm[embedding_key]) on its kNN graph (`neighbors`: a slim object with obsp connectivities
 * and distances and uns['neighbors'], as SCANPY_NEIGHBORS writes it, matched by cell name) into a slim object: cell
 * names and obsm['X_umap']. Reads the embedding and the graph only. scanpy, on CPU; rapidssinglecell/umap is the GPU
 * module. Options in scanpy_umap_args (per item) or ext.args (users): --min-dist (default 0.5), --seed (default 4).
 */
process SCANPY_UMAP {
    tag id
    label 'process_medium'
    container 'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    ext [
        prefix: { output_prefix ?: id },
        args: { scanpy_umap_args ?: '' },
    ]

    input:
    record(id: String, embedding: Path, embedding_key: String?, neighbors: Path, scanpy_umap_args: String?,
           output_prefix: String?)

    stage:
    stageAs embedding, 'input/*'
    stageAs neighbors, 'graph/*'

    output:
    record(id: id, umap: file("${task.ext.prefix}.umap.h5ad"), summary: file("${task.ext.prefix}.umap.json"))

    topic:
    record(process: task.process, tool: 'scanpy',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('scanpy'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    scanpy_umap.py --embedding ${embedding} --neighbors ${neighbors} --prefix ${task.ext.prefix} \\
        ${embedding_key ? "--key ${embedding_key}" : ''} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.umap.h5ad
    echo '{"step": "umap", "key": "X_umap"}' > ${task.ext.prefix}.umap.json
    """
}
