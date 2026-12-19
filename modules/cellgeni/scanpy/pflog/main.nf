nextflow.enable.types = true

/*
 * PFlog, the shifted centred log-ratio of the counts (scanpy >= 1.13's pp.normalize_shifted_clr): log1p(4 alpha x)
 * minus the cell's mean of it over every gene, into a normalised object: X dense float32, the cell names and the
 * genes, and no counts. alpha, the negative binomial overdispersion, is given or estimated as scanpy does, over every
 * gene; with `selected` (a feature mask, var['selected']) only those genes are written, with the values the whole
 * matrix gives them. The script computes scanpy's formula itself on the sparse counts, so that only the written genes
 * are stored densely. CPU only. Options in scanpy_pflog_args (per item) or ext.args (users): --counts-key (default
 * X), --alpha (default: estimated). `nnz`, the stored values of the input's largest matrix (from anndata/inspect), is
 * for memory config.
 */
process SCANPY_PFLOG {
    tag id
    label 'process_medium'
    container 'community.wave.seqera.io/library/python_scanpy_anndata_pandas:68d62fe75d1f2755'

    ext [
        prefix: { output_prefix ?: id },
        args: { scanpy_pflog_args ?: '' },
    ]

    input:
    record(id: String, nnz: Long?, adata: Path, selected: Path?, scanpy_pflog_args: String?, output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs selected, 'selected/*'

    output:
    record(id: id, normalized: file("${task.ext.prefix}.pflog.h5ad"), summary: file("${task.ext.prefix}.pflog.json"))

    topic:
    record(process: task.process, tool: 'scanpy',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('scanpy'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # LSF sets no TMPDIR, and /tmp/numba may be another user's
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    scanpy_pflog.py --adata ${adata} --prefix ${task.ext.prefix} ${selected ? "--selected ${selected}" : ''} \\
        ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.pflog.h5ad
    echo '{"step": "pflog"}' > ${task.ext.prefix}.pflog.json
    """
}
