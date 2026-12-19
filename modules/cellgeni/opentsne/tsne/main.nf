nextflow.enable.types = true

/*
 * t-SNE of an embedding (obsm[embedding_key]) into a slim object: cell names and obsm['X_tsne']. Reads the embedding
 * only. openTSNE, on CPU: its own neighbour search (exact below 1,000 cells, Annoy above), PCA initialisation, and its
 * schedule (250 iterations at early exaggeration 12, then 500). cuml/tsne is the GPU module, with the same options and
 * outputs. Options in opentsne_tsne_args (per item) or ext.args (users): --perplexity (default 30), --seed (default 4).
 */
process OPENTSNE_TSNE {
    tag id
    label 'process_medium'
    container 'community.wave.seqera.io/library/python_opentsne_anndata_pandas:a3dcc9435a815632'

    ext [
        prefix: { output_prefix ?: id },
        args: { opentsne_tsne_args ?: '' },
    ]

    input:
    record(id: String, embedding: Path, embedding_key: String?, opentsne_tsne_args: String?, output_prefix: String?)

    stage:
    stageAs embedding, 'input/*'

    output:
    record(id: id, tsne: file("${task.ext.prefix}.tsne.h5ad"), summary: file("${task.ext.prefix}.tsne.json"))

    topic:
    record(process: task.process, tool: 'opentsne',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('openTSNE'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    opentsne_tsne.py --embedding ${embedding} --prefix ${task.ext.prefix} --n-jobs ${task.cpus} \\
        ${embedding_key ? "--key ${embedding_key}" : ''} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.tsne.h5ad
    echo '{"step": "tsne", "key": "X_tsne"}' > ${task.ext.prefix}.tsne.json
    """
}
