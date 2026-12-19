nextflow.enable.types = true

/*
 * UMAP of an embedding (obsm[embedding_key]) on its kNN graph (`neighbors`: a slim object with obsp connectivities
 * and distances and uns['neighbors'], as the neighbors modules write it, matched by cell name) into a slim object, on
 * a GPU: cell names and obsm['X_umap']. Reads the embedding and the graph only. rapids-singlecell; scanpy/umap is the
 * CPU module, with the same options and outputs. GPU layouts repeat only on the same GPU model. Options in
 * rapidssinglecell_umap_args (per item) or ext.args (users): --min-dist (default 0.5), --seed (default 4).
 */
process RAPIDSSINGLECELL_UMAP {
    tag id
    label 'process_medium'
    label 'process_gpu'
    accelerator 1
    container 'quay.io/cellgeni/rapids-singlecell:0.18.1'

    ext [
        prefix: { output_prefix ?: id },
        args: { rapidssinglecell_umap_args ?: '' },
    ]

    input:
    record(id: String, embedding: Path, embedding_key: String?, neighbors: Path, rapidssinglecell_umap_args: String?,
           output_prefix: String?)

    stage:
    stageAs embedding, 'input/*'
    stageAs neighbors, 'graph/*'

    output:
    record(id: id, umap: file("${task.ext.prefix}.umap.h5ad"), summary: file("${task.ext.prefix}.umap.json"))

    topic:
    record(process: task.process, tool: 'rapids-singlecell',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('rapids-singlecell-cu12'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    rapidssinglecell_umap.py --embedding ${embedding} --neighbors ${neighbors} --prefix ${task.ext.prefix} \\
        ${embedding_key ? "--key ${embedding_key}" : ''} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.umap.h5ad
    echo '{"step": "umap", "key": "X_umap"}' > ${task.ext.prefix}.umap.json
    """
}
