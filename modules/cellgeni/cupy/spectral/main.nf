nextflow.enable.types = true

/*
 * Spectral embedding (Laplacian eigenmaps) of the full cosine-similarity graph of an ATAC matrix (normally
 * atac/tfidf's output; no negative values) into a slim embedding, on a GPU: cell names, obsm['X_spectral'] and
 * uns['spectral_eigenvalue']. A CuPy port of snapATAC2's matrix-free algorithm with feature weights of one;
 * snapatac2/spectral is the CPU module, with the same options and outputs. The matrix must hold fewer than 2^31 stored
 * values (cuSPARSE's int32 indices). Cells similar to no other cell are embedded at the origin. `selected`, an
 * optional feature mask (var['selected']), limits it to those features. `nnz`, the matrix's stored values, is for
 * memory config. Options in cupy_spectral_args (per item) or ext.args (users): --matrix-key (default X), --n-comps
 * (default 50), --no-weighted-by-sd, --seed (default 4).
 */
process CUPY_SPECTRAL {
    tag id
    label 'process_high'
    label 'process_gpu'
    accelerator 1
    container 'quay.io/cellgeni/rapids-singlecell:0.18.1'

    ext [
        prefix: { output_prefix ?: id },
        args: { cupy_spectral_args ?: '' },
    ]

    input:
    record(id: String, nnz: Long?, adata: Path, selected: Path?, cupy_spectral_args: String?, output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs selected, 'selected/*'

    output:
    record(id: id, embedding: file("${task.ext.prefix}.spectral.h5ad"),
           summary: file("${task.ext.prefix}.spectral.json"))

    topic:
    record(process: task.process, tool: 'cupy',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('cupy-cuda12x'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    cupy_spectral.py --adata ${adata} --prefix ${task.ext.prefix} ${selected ? "--selected ${selected}" : ''} \\
        ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.spectral.h5ad
    echo '{"step": "spectral", "key": "X_spectral"}' > ${task.ext.prefix}.spectral.json
    """
}
