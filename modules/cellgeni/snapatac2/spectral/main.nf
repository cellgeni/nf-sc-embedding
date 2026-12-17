nextflow.enable.types = true

/*
 * Spectral embedding (Laplacian eigenmaps) of the full cosine-similarity graph of an ATAC matrix (normally
 * atac/tfidf's output; no negative values) into a slim embedding: cell names, obsm['X_spectral'] and
 * uns['spectral_eigenvalue']. snapATAC2's matrix-free algorithm with feature weights of one: snapATAC2 on CPU, a CuPy
 * port when the task has an accelerator. Cells similar to no other cell are embedded at the origin. `selected`, an
 * optional feature mask (var['selected']), limits it to those features. Options in snapatac2_spectral_args (per item)
 * or ext.args (users): --matrix-key (default X), --n-comps (default 50), --no-weighted-by-sd, --seed (default 4).
 */
process SNAPATAC2_SPECTRAL {
    tag id
    label 'process_high'
    label 'process_gpu'
    container task.accelerator ?
        'quay.io/cellgeni/rapids-singlecell:0.18.1' :
        'community.wave.seqera.io/library/python_pip_gcc_conda-gcc-specs_pruned:b8199b0e3c90fd81'

    ext [
        prefix: { output_prefix ?: id },
        args: { snapatac2_spectral_args ?: '' },
    ]

    input:
    record(id: String, meta: Record?, adata: Path, selected: Path?, snapatac2_spectral_args: String?,
           output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs selected, 'selected/*'

    output:
    record(id: id, meta: meta, embedding: file("${task.ext.prefix}.spectral.h5ad"),
           summary: file("${task.ext.prefix}.spectral.json"))

    topic:
    record(
        process: task.process,
        tool: task.accelerator ? 'cupy' : 'snapatac2',
        version: eval("python3 -c \"import importlib.metadata as m; print(m.version('${task.accelerator ? 'cupy-cuda12x' : 'snapatac2'}'))\"")
    ) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp/nxf-\$(id -u)}  # LSF sets no TMPDIR, and /tmp/numba may be another user's
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    snapatac2_spectral.py --adata ${adata} --prefix ${task.ext.prefix} --threads ${task.cpus} \\
        ${selected ? "--selected ${selected}" : ''} ${task.accelerator ? '--gpu' : ''} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.spectral.h5ad
    echo '{"step": "spectral", "key": "X_spectral"}' > ${task.ext.prefix}.spectral.json
    """
}
