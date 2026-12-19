nextflow.enable.types = true

/*
 * PCA of an RNA matrix (normally the log-normalised highly variable genes from scanpy/hvg) into a slim embedding: cell
 * names, obsm['X_pca'], varm['PCs'] and uns['pca']. scanpy, on CPU; rapidssinglecell/pca is the GPU module. `selected`,
 * an optional feature mask (var['selected']), limits it to those genes. `nnz`, the matrix's stored values, is for
 * memory config. Options in scanpy_pca_args (per item) or ext.args (users): --matrix-key (default X), --n-comps
 * (default 50, capped by the data), --scale, --scale-max-value, --no-zero-center, --svd-solver, --seed (default 4).
 */
process SCANPY_PCA {
    tag id
    label 'process_medium'
    container 'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    ext [
        prefix: { output_prefix ?: id },
        args: { scanpy_pca_args ?: '' },
    ]

    input:
    record(id: String, nnz: Long?, adata: Path, selected: Path?, scanpy_pca_args: String?, output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs selected, 'selected/*'

    output:
    record(id: id, embedding: file("${task.ext.prefix}.pca.h5ad"), summary: file("${task.ext.prefix}.pca.json"))

    topic:
    record(process: task.process, tool: 'scanpy',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('scanpy'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    scanpy_pca.py --adata ${adata} --prefix ${task.ext.prefix} ${selected ? "--selected ${selected}" : ''} \\
        ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.pca.h5ad
    echo '{"step": "pca", "key": "X_pca"}' > ${task.ext.prefix}.pca.json
    """
}
