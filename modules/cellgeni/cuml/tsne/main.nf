nextflow.enable.types = true

/*
 * t-SNE of an embedding (obsm[embedding_key]) into a slim object, on a GPU: cell names and obsm['X_tsne']. Reads the
 * embedding only. cuML's TSNE, called directly and set as opentsne/tsne (the CPU module, with the same options and
 * outputs) sets openTSNE: exact neighbours (brute force), PCA initialisation, 250 iterations at early exaggeration 12
 * and then 500, cuML's adaptive mode off. cuML's t-SNE is not fully deterministic, even with a seed. Options in
 * cuml_tsne_args (per item) or ext.args (users): --perplexity (default 30), --seed (default 4).
 */
process CUML_TSNE {
    tag id
    label 'process_medium'
    label 'process_gpu'
    accelerator 1
    container 'quay.io/cellgeni/rapids-singlecell:0.18.1'

    ext [
        prefix: { output_prefix ?: id },
        args: { cuml_tsne_args ?: '' },
    ]

    input:
    record(id: String, embedding: Path, embedding_key: String?, cuml_tsne_args: String?, output_prefix: String?)

    stage:
    stageAs embedding, 'input/*'

    output:
    record(id: id, tsne: file("${task.ext.prefix}.tsne.h5ad"), summary: file("${task.ext.prefix}.tsne.json"))

    topic:
    record(process: task.process, tool: 'cuml',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('cuml-cu12'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    cuml_tsne.py --embedding ${embedding} --prefix ${task.ext.prefix} \\
        ${embedding_key ? "--key ${embedding_key}" : ''} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.tsne.h5ad
    echo '{"step": "tsne", "key": "X_tsne"}' > ${task.ext.prefix}.tsne.json
    """
}
