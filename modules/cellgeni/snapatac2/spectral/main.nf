nextflow.enable.types = true

/*
 * Spectral embedding of ATAC counts into a slim embedding: cell names, obsm['X_spectral'] and
 * uns['spectral_eigenvalue']. snapATAC2 on CPU, a CuPy port of its cosine algorithm when the task has an accelerator.
 * Cells similar to no other cell (most have no counts in the features) are embedded at the origin. `selected` is an
 * optional feature mask from snapatac2/selectfeatures. Options in snapatac2_spectral_args (per item) or ext.args
 * (users): --counts-key (default X), --n-comps (default 30), --distance-metric cosine|jaccard, --no-weighted-by-sd,
 * --sample-size (CPU only), --seed.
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
