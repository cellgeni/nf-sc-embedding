nextflow.enable.types = true

/*
 * Figures of one dataset's runs on low-dimensional coordinates (`basis`: umap or tsne, each run's obsm['X_<basis>']),
 * coloured by obs columns and genes with scanpy's `color` argument: one comparison per colour with a panel per run
 * (plots/<basis>/<colour>[.<page>].png), and one PNG per run and colour, in a folder per colour
 * (plots/<basis>/<colour>/<run>.png; cells without colours). A gene is named by its var name (gene id) or by
 * var['gene_symbols']. `coords` and `names` are in the same order. With --spatial-key, when the dataset has the cells'
 * coordinates (an obsm entry), the cells at their coordinates too, once per colour, a panel per slice
 * (plots/spatial/<colour>.png).
 * Options in scanpy_plotembedding_args (per item) or ext.args (users): --color (comma-separated), --counts-key
 * (gene colours), --dpi (default 150), --point-size, --ncols, --max-panels, --spatial-key (the coordinates' obsm
 * key), --slice-key (an obs column; missing: one slice).
 * `nnz`, the stored values of the input's largest matrix (from anndata/inspect), is for memory config.
 */
process SCANPY_PLOTEMBEDDING {
    tag id
    label 'process_low'
    container 'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    ext [
        prefix: { output_prefix ?: id },
        args: { scanpy_plotembedding_args ?: '' },
    ]

    input:
    record(id: String, nnz: Long?, adata: Path, coords: List<Path>, names: List<String>, basis: String,
           scanpy_plotembedding_args: String?, output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    // Coordinates can share a file name (in this pipeline a UMAP is <task>.umap.umap.h5ad, e.g.
    // atlas.rna.pca-02.umap.umap.h5ad, and runs that share a task list the same file), so each gets its own directory
    stageAs coords, 'coords*/*'

    output:
    record(id: id, plots: files('plots/**.png'))

    topic:
    record(process: task.process, tool: 'scanpy',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('scanpy'))\"")) >> 'versions'

    script:
    """
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    scanpy_plotembedding.py --adata ${adata} --coords ${coords.join(' ')} --names ${names.join(' ')} \
        --basis ${basis} ${task.ext.args}
    """

    stub:
    """
    mkdir -p plots/${basis}/cells
    ${names.collect { n -> "touch plots/${basis}/cells/${n}.png" }.join('\n')}
    """
}
