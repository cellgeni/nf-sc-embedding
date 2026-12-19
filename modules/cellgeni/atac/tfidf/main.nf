nextflow.enable.types = true

/*
 * TF-IDF of ATAC counts, with muon's formula, into a normalised object: X the TF-IDF, the cell names and the features,
 * and no counts. Cell totals are over every feature; with `selected` (a feature mask, var['selected'], e.g. from
 * snapatac2/selectfeatures) only those features are written. CPU only. Options in atac_tfidf_args (per item) or
 * ext.args (users): --counts-key (default X), --scale-factor (default 1e4).
 * `nnz`, the stored values of the input's largest matrix (from anndata/inspect), is for memory config.
 */
process ATAC_TFIDF {
    tag id
    label 'process_medium'
    container 'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    ext [
        prefix: { output_prefix ?: id },
        args: { atac_tfidf_args ?: '' },
    ]

    input:
    record(id: String, nnz: Long?, adata: Path, selected: Path?, atac_tfidf_args: String?, output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs selected, 'selected/*'

    output:
    record(id: id, normalized: file("${task.ext.prefix}.tfidf.h5ad"),
           summary: file("${task.ext.prefix}.tfidf.json"))

    topic:
    record(process: task.process, tool: 'scipy',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('scipy'))\"")) >> 'versions'

    script:
    """
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    atac_tfidf.py --adata ${adata} --prefix ${task.ext.prefix} ${selected ? "--selected ${selected}" : ''} \\
        ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.tfidf.h5ad
    echo '{"step": "tfidf"}' > ${task.ext.prefix}.tfidf.json
    """
}
