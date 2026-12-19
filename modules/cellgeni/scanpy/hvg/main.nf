nextflow.enable.types = true

/*
 * Select highly variable genes with scanpy. Without `normalized`, into a feature mask: every gene with var['selected']
 * and the selection statistics, and no cells. With `normalized` (from scanpy/log1pnorm), into the selected genes of
 * that object. seurat and cell_ranger select on the normalised values, so they need it; seurat_v3, seurat_v3_paper and
 * pearson_residuals (scanpy's experimental highly_variable_genes) select on the counts of `adata`. CPU only. Options
 * in scanpy_hvg_args (per item) or ext.args (users): --counts-key (default X), --flavor (seurat, cell_ranger,
 * seurat_v3, seurat_v3_paper, pearson_residuals), --n-top-genes (default 5000), --batch-key.
 * `nnz`, the stored values of the input's largest matrix (from anndata/inspect), is for memory config.
 */
process SCANPY_HVG {
    tag id
    label 'process_medium'
    container 'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    ext [
        prefix: { output_prefix ?: id },
        args: { scanpy_hvg_args ?: '' },
    ]

    input:
    record(id: String, nnz: Long?, adata: Path, normalized: Path?, scanpy_hvg_args: String?, output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs normalized, 'normalized/*'

    output:
    record(id: id, selected: file("${task.ext.prefix}.hvg.h5ad"), summary: file("${task.ext.prefix}.hvg.json"))

    topic:
    record(process: task.process, tool: 'scanpy',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('scanpy'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    scanpy_hvg.py --adata ${adata} --prefix ${task.ext.prefix} ${normalized ? "--normalized ${normalized}" : ''} \\
        ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.hvg.h5ad
    echo '{"step": "hvg"}' > ${task.ext.prefix}.hvg.json
    """
}
