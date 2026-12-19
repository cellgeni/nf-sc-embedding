nextflow.enable.types = true

/*
 * Joint spectral embedding of a multiome dataset's two modalities (snapATAC2's tl.multi_spectral): each modality's
 * cosine-similarity graph, features weighted by IDF, added with equal weights, and the leading eigenvectors of the
 * normalised sum. Reads each modality's counts (same cells, matched by name) in its run's features: those of
 * `gex_features` and `atac_features` (objects whose var_names are kept, normally the matrix each run's embedding
 * read), or of `gex_selected` and `atac_selected` (feature masks, var['selected']), or every feature. Writes a slim
 * embedding (cell names, obsm['X_multispectral'] and uns['multispectral_eigenvalue'], in the gex object's order) and
 * a JSON summary. snapATAC2, on CPU. Cells similar to no other cell in either modality are embedded at the origin.
 * `nnz`, the two objects' stored values, is for memory config. Options in snapatac2_multispectral_args (per item) or
 * ext.args (users): --gex-key and --atac-key (default X), --n-comps (default 30), --no-weighted-by-sd, --seed
 * (default 4).
 */
process SNAPATAC2_MULTISPECTRAL {
    tag id
    label 'process_high'
    container 'community.wave.seqera.io/library/python_pip_gcc_conda-gcc-specs_pruned:b8199b0e3c90fd81'

    ext [
        prefix: { output_prefix ?: id },
        args: { snapatac2_multispectral_args ?: '' },
    ]

    input:
    record(id: String, nnz: Long?, gex: Path, gex_features: Path?, gex_selected: Path?, atac: Path,
           atac_features: Path?, atac_selected: Path?, snapatac2_multispectral_args: String?, output_prefix: String?)

    stage:
    stageAs gex, 'gex/*'
    stageAs gex_features, 'gex_features/*'
    stageAs gex_selected, 'gex_selected/*'
    stageAs atac, 'atac/*'
    stageAs atac_features, 'atac_features/*'
    stageAs atac_selected, 'atac_selected/*'

    output:
    record(id: id, embedding: file("${task.ext.prefix}.multispectral.h5ad"),
           summary: file("${task.ext.prefix}.multispectral.json"))

    topic:
    record(process: task.process, tool: 'snapatac2',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('snapatac2'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    snapatac2_multispectral.py --gex ${gex} --atac ${atac} --prefix ${task.ext.prefix} \\
        ${gex_features ? "--gex-features ${gex_features}" : ''} ${gex_selected ? "--gex-selected ${gex_selected}" : ''} \\
        ${atac_features ? "--atac-features ${atac_features}" : ''} ${atac_selected ? "--atac-selected ${atac_selected}" : ''} \\
        ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.multispectral.h5ad
    echo '{"step": "multispectral", "key": "X_multispectral"}' > ${task.ext.prefix}.multispectral.json
    """
}
