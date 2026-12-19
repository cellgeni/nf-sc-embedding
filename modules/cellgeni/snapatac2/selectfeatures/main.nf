nextflow.enable.types = true

/*
 * Select informative ATAC features with snapATAC2 into a feature mask: every feature of the input with
 * var['selected'] and var['count'], and no cells; with --subset, into the selected features of the input instead.
 * CPU only. Options in snapatac2_selectfeatures_args (per item) or ext.args (users): --counts-key (default X),
 * --n-features (default 100000), --filter-lower-quantile, --filter-upper-quantile (default 0.005 each), --whitelist,
 * --blacklist (BED), --subset.
 * `nnz`, the stored values of the input's largest matrix (from anndata/inspect), is for memory config.
 */
process SNAPATAC2_SELECTFEATURES {
    tag id
    label 'process_medium'
    container 'community.wave.seqera.io/library/python_pip_gcc_conda-gcc-specs_pruned:b8199b0e3c90fd81'

    ext [
        prefix: { output_prefix ?: id },
        args: { snapatac2_selectfeatures_args ?: '' },
    ]

    input:
    record(id: String, nnz: Long?, adata: Path, snapatac2_selectfeatures_args: String?, output_prefix: String?)

    stage:
    stageAs adata, 'input/*'

    output:
    record(id: id, selected: file("${task.ext.prefix}.selectfeatures.h5ad"),
           summary: file("${task.ext.prefix}.selectfeatures.json"))

    topic:
    record(process: task.process, tool: 'snapatac2',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('snapatac2'))\"")) >> 'versions'

    script:
    """
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    snapatac2_selectfeatures.py --adata ${adata} --prefix ${task.ext.prefix} --threads ${task.cpus} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.selectfeatures.h5ad
    echo '{"step": "selectfeatures"}' > ${task.ext.prefix}.selectfeatures.json
    """
}
