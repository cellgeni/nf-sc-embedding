nextflow.enable.types = true

/*
 * PCA of an RNA matrix (normally the log-normalised highly variable genes from scanpy/hvg) into a slim embedding, on
 * a GPU: cell names, obsm['X_pca'], varm['PCs'] and uns['pca']. rapids-singlecell; genes with no stored value get zero
 * loadings. scanpy/pca is the CPU module, with the same options and outputs. `selected`, an optional feature mask
 * (var['selected']), limits it to those genes. `nnz`, the matrix's stored values, is for memory config. Options in
 * rapidssinglecell_pca_args (per item) or ext.args (users): --matrix-key (default X), --n-comps (default 50, capped by
 * the data), --scale, --scale-max-value, --no-zero-center, --svd-solver, --seed (default 4).
 */
process RAPIDSSINGLECELL_PCA {
    tag id
    label 'process_medium'
    label 'process_gpu'
    accelerator 1
    container 'quay.io/cellgeni/rapids-singlecell:0.18.1'

    ext [
        prefix: { output_prefix ?: id },
        args: { rapidssinglecell_pca_args ?: '' },
    ]

    input:
    record(id: String, nnz: Long?, adata: Path, selected: Path?, rapidssinglecell_pca_args: String?,
           output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs selected, 'selected/*'

    output:
    record(id: id, embedding: file("${task.ext.prefix}.pca.h5ad"), summary: file("${task.ext.prefix}.pca.json"))

    topic:
    record(process: task.process, tool: 'rapids-singlecell',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('rapids-singlecell-cu12'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    rapidssinglecell_pca.py --adata ${adata} --prefix ${task.ext.prefix} ${selected ? "--selected ${selected}" : ''} \\
        ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.pca.h5ad
    echo '{"step": "pca", "key": "X_pca"}' > ${task.ext.prefix}.pca.json
    """
}
