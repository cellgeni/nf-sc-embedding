nextflow.enable.types = true

/*
 * Normalise, log1p and select highly variable genes of an RNA object into a prepared object: the selected genes
 * only, X log-normalised and layers['counts'] their counts. scanpy on CPU, rapids-singlecell when the task has an
 * accelerator. Options in scanpy_preprocess_args (per item) or ext.args (users): --counts-key (default X),
 * --target-sum, --flavor (seurat, cell_ranger, seurat_v3, seurat_v3_paper), --n-top-genes, --batch-key.
 */
process SCANPY_PREPROCESS {
    tag id
    label 'process_medium'
    label 'process_gpu'
    container task.accelerator ?
        'quay.io/cellgeni/rapids-singlecell:0.18.1' :
        'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    ext [
        prefix: { output_prefix ?: id },
        args: { scanpy_preprocess_args ?: '' },
    ]

    input:
    record(id: String, meta: Record?, adata: Path, scanpy_preprocess_args: String?, output_prefix: String?)

    stage:
    stageAs adata, 'input/*'

    output:
    record(id: id, meta: meta, prepared: file("${task.ext.prefix}.preprocess.h5ad"),
           summary: file("${task.ext.prefix}.preprocess.json"))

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
    scanpy_preprocess.py --adata ${adata} --prefix ${task.ext.prefix} ${task.accelerator ? '--gpu' : ''} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.preprocess.h5ad
    echo '{"step": "preprocess"}' > ${task.ext.prefix}.preprocess.json
    """
}
