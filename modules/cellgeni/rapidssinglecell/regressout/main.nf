nextflow.enable.types = true

/*
 * Residual regression of an RNA matrix (normally the log-normalised highly variable genes from scanpy/hvg), on a GPU:
 * regresses obs covariates out of each gene (rapids-singlecell's pp.regress_out) and writes the residuals as a dense
 * float32 X with the cell and gene names. scanpy/regressout is the CPU module, with the same options and outputs. The matrix is `matrix`'s, or
 * `adata`'s when it is null; the covariates are `adata`'s obs columns, matched by cell name (total_counts and
 * n_genes_by_counts are computed from its counts when it has no such column). `selected`, an optional feature mask
 * (var['selected']), limits it to those genes. `nnz`, the matrix's stored values, is for memory config. Options in
 * rapidssinglecell_regressout_args (per item) or ext.args (users): --keys (required: obs columns joined by commas),
 * --matrix-key (default X), --counts-key (default X).
 */
process RAPIDSSINGLECELL_REGRESSOUT {
    tag id
    label 'process_medium'
    label 'process_gpu'
    accelerator 1
    container 'quay.io/cellgeni/rapids-singlecell:0.18.1'

    ext [
        prefix: { output_prefix ?: id },
        args: { rapidssinglecell_regressout_args ?: '' },
    ]

    input:
    record(id: String, nnz: Long?, adata: Path, matrix: Path?, selected: Path?,
           rapidssinglecell_regressout_args: String?, output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs matrix, 'matrix/*'
    stageAs selected, 'selected/*'

    output:
    record(id: id, regressed: file("${task.ext.prefix}.regress.h5ad"), summary: file("${task.ext.prefix}.regress.json"))

    topic:
    record(process: task.process, tool: 'rapids-singlecell',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('rapids-singlecell-cu12'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    rapidssinglecell_regressout.py --adata ${adata} --prefix ${task.ext.prefix} ${matrix ? "--matrix ${matrix}" : ''} \\
        ${selected ? "--selected ${selected}" : ''} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.regress.h5ad
    echo '{"step": "regress"}' > ${task.ext.prefix}.regress.json
    """
}
