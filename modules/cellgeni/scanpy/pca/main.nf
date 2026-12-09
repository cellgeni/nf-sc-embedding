nextflow.enable.types = true

/*
 * PCA of a prepared RNA object (X log-normalised, selected genes only) into a slim embedding: cell names,
 * obsm['X_pca'], varm['PCs'] and uns['pca']. scanpy on CPU, rapids-singlecell when the task has an accelerator.
 * Options in scanpy_pca_args (per item) or ext.args (users): --n-comps (default 50, capped by the data), --scale,
 * --scale-max-value, --no-zero-center, --svd-solver, --seed (default 0).
 */
process SCANPY_PCA {
    tag id
    label 'process_medium'
    label 'process_gpu'
    container task.accelerator ?
        'quay.io/cellgeni/rapids-singlecell:0.18.1' :
        'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    ext [
        prefix: { output_prefix ?: id },
        args: { scanpy_pca_args ?: '' },
    ]

    input:
    record(id: String, meta: Record?, adata: Path, scanpy_pca_args: String?, output_prefix: String?)

    stage:
    stageAs adata, 'input/*'

    output:
    record(id: id, meta: meta, embedding: file("${task.ext.prefix}.pca.h5ad"), summary: file("${task.ext.prefix}.pca.json"))

    topic:
    record(
        process: task.process,
        tool: task.accelerator ? 'rapids-singlecell' : 'scanpy',
        version: eval("python3 -c \"import importlib.metadata as m; print(m.version('${task.accelerator ? 'rapids-singlecell-cu12' : 'scanpy'}'))\"")
    ) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp/nxf-\$(id -u)}  # LSF sets no TMPDIR, and /tmp/numba may be another user's
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    scanpy_pca.py --adata ${adata} --prefix ${task.ext.prefix} ${task.accelerator ? '--gpu' : ''} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.pca.h5ad
    echo '{"step": "pca", "key": "X_pca"}' > ${task.ext.prefix}.pca.json
    """
}
