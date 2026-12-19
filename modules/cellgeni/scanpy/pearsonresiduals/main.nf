nextflow.enable.types = true

/*
 * Analytic Pearson residuals of the counts (Lause et al. 2021, scanpy's experimental normalize_pearson_residuals), into
 * a normalised object: X the residuals, dense float32, the cell names and the genes, and no counts. The totals of the
 * negative binomial's expected counts are over every gene; with `selected` (a feature mask, var['selected']) only those
 * genes are written, with the values the whole matrix gives them. The script computes scanpy's formula itself, block by
 * block, so that only the written genes are stored densely. CPU only. Options in scanpy_pearsonresiduals_args (per
 * item) or ext.args (users): --counts-key (default X), --theta (default 100), --clip (default sqrt(number of cells)).
 * `nnz`, the stored values of the input's largest matrix (from anndata/inspect), is for memory config.
 */
process SCANPY_PEARSONRESIDUALS {
    tag id
    label 'process_medium'
    container 'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    ext [
        prefix: { output_prefix ?: id },
        args: { scanpy_pearsonresiduals_args ?: '' },
    ]

    input:
    record(id: String, nnz: Long?, adata: Path, selected: Path?, scanpy_pearsonresiduals_args: String?,
           output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs selected, 'selected/*'

    output:
    record(id: id, normalized: file("${task.ext.prefix}.pearson_residuals.h5ad"),
           summary: file("${task.ext.prefix}.pearson_residuals.json"))

    topic:
    record(process: task.process, tool: 'scanpy',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('scanpy'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # LSF sets no TMPDIR, and /tmp/numba may be another user's
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    scanpy_pearsonresiduals.py --adata ${adata} --prefix ${task.ext.prefix} ${selected ? "--selected ${selected}" : ''} \\
        ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.pearson_residuals.h5ad
    echo '{"step": "pearson_residuals"}' > ${task.ext.prefix}.pearson_residuals.json
    """
}
