nextflow.enable.types = true

/*
 * Scaling of an RNA matrix (normally the log-normalised highly variable genes from scanpy/hvg, or their residuals from
 * scanpy/regressout), each gene across all cells or within each group of an obs column: z-scores (scanpy's pp.scale,
 * once per group with mask_obs) or robust scores, (x - median) / (1.4826 MAD), with the gene's standard deviation where
 * its MAD is 0; both clipped at --max-value. Writes a dense float32 X with the cell and gene names. scanpy, on CPU. The
 * matrix is `matrix`'s, or `adata`'s when it is null; the groups are `adata`'s obs column, matched by cell name.
 * `selected`, an optional feature mask (var['selected']), limits it to those genes. `nnz`, the matrix's stored values,
 * is for memory config. Options in scanpy_scale_args (per item) or ext.args (users): --method (required: zscore or
 * robust), --by (an obs column; default all cells together), --max-value (default no clipping), --matrix-key
 * (default X).
 */
process SCANPY_SCALE {
    tag id
    label 'process_medium'
    container 'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    ext [
        prefix: { output_prefix ?: id },
        args: { scanpy_scale_args ?: '' },
    ]

    input:
    record(id: String, nnz: Long?, adata: Path, matrix: Path?, selected: Path?, scanpy_scale_args: String?,
           output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs matrix, 'matrix/*'
    stageAs selected, 'selected/*'

    output:
    record(id: id, scaled: file("${task.ext.prefix}.scale.h5ad"), summary: file("${task.ext.prefix}.scale.json"))

    topic:
    record(process: task.process, tool: 'scanpy',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('scanpy'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # LSF sets no TMPDIR, and /tmp/numba may be another user's
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    scanpy_scale.py --adata ${adata} --prefix ${task.ext.prefix} ${matrix ? "--matrix ${matrix}" : ''} \\
        ${selected ? "--selected ${selected}" : ''} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.scale.h5ad
    echo '{"step": "scale"}' > ${task.ext.prefix}.scale.json
    """
}
