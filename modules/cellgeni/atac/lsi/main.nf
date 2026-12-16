nextflow.enable.types = true

/*
 * LSI of ATAC counts (TF-IDF with muon's formula, then a truncated SVD) into a slim embedding: cell names,
 * obsm['X_lsi'] and uns['lsi']. NumPy/SciPy on CPU, CuPy when the task has an accelerator. `selected` is a feature
 * mask from snapatac2/selectfeatures: TF-IDF divides by each cell's counts over every feature, and the SVD is of the
 * selected ones. Options in atac_lsi_args (per item) or ext.args (users): --counts-key (default X), --scale-factor
 * (default 1e4), --n-comps (default 50), --no-scale-embeddings, --drop-first, --seed (default 4). On CPU, ARPACK's
 * sparse products use every thread of the task.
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
    record(id: String, meta: Record?, adata: Path, selected: Path, atac_lsi_args: String?, output_prefix: String?)

    stage:
    stageAs adata, 'input/*'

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
    atac_lsi.py --adata ${adata} --selected ${selected} --prefix ${task.ext.prefix} \\
        ${task.accelerator ? '--gpu' : ''} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.lsi.h5ad
    echo '{"step": "lsi", "key": "X_lsi"}' > ${task.ext.prefix}.lsi.json
    """
}
