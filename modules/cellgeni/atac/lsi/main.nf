nextflow.enable.types = true

/*
 * LSI of an ATAC matrix (the truncated SVD that follows TF-IDF; normally atac/tfidf's output) into a slim embedding:
 * cell names, obsm['X_lsi'] and uns['lsi']. NumPy/SciPy on CPU, CuPy when the task has an accelerator. `selected`, an
 * optional feature mask (var['selected']), limits the SVD to those features. Options in atac_lsi_args (per item) or
 * ext.args (users): --matrix-key (default X), --n-comps (default 50), --no-scale-embeddings, --drop-first, --seed
 * (default 4). On CPU, ARPACK's sparse products use every thread of the task.
 */
process ATAC_LSI {
    tag id
    label 'process_high'
    label 'process_gpu'
    container task.accelerator ?
        'quay.io/cellgeni/rapids-singlecell:0.18.1' :
        'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    ext [
        prefix: { output_prefix ?: id },
        args: { atac_lsi_args ?: '' },
    ]

    input:
    record(id: String, meta: Record?, adata: Path, selected: Path?, atac_lsi_args: String?, output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs selected, 'selected/*'

    output:
    record(id: id, meta: meta, embedding: file("${task.ext.prefix}.lsi.h5ad"), summary: file("${task.ext.prefix}.lsi.json"))

    topic:
    record(
        process: task.process,
        tool: task.accelerator ? 'cupy' : 'scipy',
        version: eval("python3 -c \"import importlib.metadata as m; print(m.version('${task.accelerator ? 'cupy-cuda12x' : 'scipy'}'))\"")
    ) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp/nxf-\$(id -u)}  # LSF sets no TMPDIR, and /tmp/numba may be another user's
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    atac_lsi.py --adata ${adata} --prefix ${task.ext.prefix} ${selected ? "--selected ${selected}" : ''} \\
        ${task.accelerator ? '--gpu' : ''} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.lsi.h5ad
    echo '{"step": "lsi", "key": "X_lsi"}' > ${task.ext.prefix}.lsi.json
    """
}
