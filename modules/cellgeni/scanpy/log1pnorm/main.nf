nextflow.enable.types = true

/*
 * Normalise each cell's total counts, then log1p (scanpy's normalize_total and log1p), into a normalised object: X
 * log-normalised, the cell names and the genes, and no counts. Cell totals are over every gene; with `selected` (a
 * feature mask, var['selected']) only those genes are written. CPU only. Options in scanpy_log1pnorm_args (per item)
 * or ext.args (users): --counts-key (default X), --target-sum (default: the median total).
 * `nnz`, the stored values of the input's largest matrix (from anndata/inspect), is for memory config.
 */
process SCANPY_LOG1PNORM {
    tag id
    label 'process_medium'
    container 'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    ext [
        prefix: { output_prefix ?: id },
        args: { scanpy_log1pnorm_args ?: '' },
    ]

    input:
    record(id: String, nnz: Long?, adata: Path, selected: Path?, scanpy_log1pnorm_args: String?,
           output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs selected, 'selected/*'

    output:
    record(id: id, normalized: file("${task.ext.prefix}.log1pnorm.h5ad"),
           summary: file("${task.ext.prefix}.log1pnorm.json"))

    topic:
    record(process: task.process, tool: 'scanpy',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('scanpy'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    scanpy_log1pnorm.py --adata ${adata} --prefix ${task.ext.prefix} ${selected ? "--selected ${selected}" : ''} \\
        ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.log1pnorm.h5ad
    echo '{"step": "log1pnorm"}' > ${task.ext.prefix}.log1pnorm.json
    """
}
