nextflow.enable.types = true

/*
 * MOFA+ (Argelaguet et al. 2020): a factor model of a multiome dataset's RNA and ATAC matrices (normally the
 * normalised, selected features each modality's embedding read; same cells, matched by name), whose factors are one
 * embedding of both. Writes a slim embedding (cell names and obsm['X_mofa'], in the gex object's order) and a JSON
 * summary with the variance each factor explains in each modality. mofapy2 through muon, on CPU; MOFA+ holds both
 * matrices dense, with copies (about cells x features x 17 bytes). `gex_selected` and `atac_selected`, optional
 * feature masks (var['selected']), limit a matrix to those features. `nnz`, the two matrices' stored values, is for
 * memory config.
 * Options in mofapy2_mofa_args (per item) or ext.args (users): --gex-key and --atac-key (default X), --n-factors
 * (default 10), --seed (default 4).
 */
process MOFAPY2_MOFA {
    tag id
    label 'process_high'
    container 'community.wave.seqera.io/library/python_muon_mudata_mofapy2_pruned:f1639873f9bbbdff'

    ext [
        prefix: { output_prefix ?: id },
        args: { mofapy2_mofa_args ?: '' },
    ]

    input:
    record(id: String, nnz: Long?, gex: Path, gex_selected: Path?, atac: Path, atac_selected: Path?,
           mofapy2_mofa_args: String?, output_prefix: String?)

    stage:
    stageAs gex, 'gex/*'
    stageAs gex_selected, 'gex_selected/*'
    stageAs atac, 'atac/*'
    stageAs atac_selected, 'atac_selected/*'

    output:
    record(id: id, embedding: file("${task.ext.prefix}.mofa.h5ad"), summary: file("${task.ext.prefix}.mofa.json"))

    topic:
    record(process: task.process, tool: 'mofapy2',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('mofapy2'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    mofapy2_mofa.py --gex ${gex} --atac ${atac} --prefix ${task.ext.prefix} \\
        ${gex_selected ? "--gex-selected ${gex_selected}" : ''} ${atac_selected ? "--atac-selected ${atac_selected}" : ''} \\
        ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.mofa.h5ad
    echo '{"step": "mofa", "key": "X_mofa"}' > ${task.ext.prefix}.mofa.json
    """
}
