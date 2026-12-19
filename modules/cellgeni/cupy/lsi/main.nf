nextflow.enable.types = true

/*
 * LSI of an ATAC matrix (the truncated SVD that follows TF-IDF; normally atac/tfidf's output) into a slim embedding, on
 * a GPU: cell names, obsm['X_lsi'] and uns['lsi']. cupyx's svds; atac/lsi is the CPU module, with the same options and
 * outputs. The matrix must hold fewer than 2^31 stored values (cuSPARSE's int32 indices). `selected`, an optional
 * feature mask (var['selected']), limits the SVD to those features. `nnz`, the matrix's stored values, is for memory
 * config. Options in cupy_lsi_args (per item) or ext.args (users): --matrix-key (default X), --n-comps (default 50),
 * --no-scale-embeddings, --drop-first, --seed (default 4).
 */
process CUPY_LSI {
    tag id
    label 'process_high'
    label 'process_gpu'
    accelerator 1
    container 'quay.io/cellgeni/rapids-singlecell:0.18.1'

    ext [
        prefix: { output_prefix ?: id },
        args: { cupy_lsi_args ?: '' },
    ]

    input:
    record(id: String, nnz: Long?, adata: Path, selected: Path?, cupy_lsi_args: String?, output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs selected, 'selected/*'

    output:
    record(id: id, embedding: file("${task.ext.prefix}.lsi.h5ad"), summary: file("${task.ext.prefix}.lsi.json"))

    topic:
    record(process: task.process, tool: 'cupy',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('cupy-cuda12x'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    cupy_lsi.py --adata ${adata} --prefix ${task.ext.prefix} ${selected ? "--selected ${selected}" : ''} \\
        ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.lsi.h5ad
    echo '{"step": "lsi", "key": "X_lsi"}' > ${task.ext.prefix}.lsi.json
    """
}
