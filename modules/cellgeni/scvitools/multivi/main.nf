nextflow.enable.types = true

/*
 * MultiVI (Ashuach et al. 2023): a variational autoencoder of a multiome dataset's RNA counts and ATAC accessibility
 * on the same cells (matched by name), trained with scvi-tools, whose latent means are one embedding of both. Each
 * modality is the counts in its run's features: those of `<modality>_features` (an object whose var_names are
 * kept), or of the mask `<modality>_selected` (var['selected']), or every feature; they must be non-negative
 * integers. Writes a slim embedding (cell names and obsm['X_multivi'], in the gex object's order), the trained model
 * (a folder: model.pt and history.csv) and a JSON summary. One image serves both engines: `engine` gpu gives the task
 * an accelerator and trains on the GPU, failing rather than falling back to the CPU; cpu or null trains on the CPU.
 * `nnz`, the two counts objects' stored values, is for memory config.
 * Options in scvitools_multivi_args (per item) or ext.args (users): --gex-key and --atac-key (default X),
 * --batch-key (an obs column of gex; none: no batch; a missing column is one batch), --n-hidden (default sqrt(peaks)),
 * --n-latent (default sqrt(n_hidden)), --max-epochs (500; training stops early when the validation loss stops
 * improving), --seed (4).
 */
process SCVITOOLS_MULTIVI {
    tag id
    label 'process_high'
    label 'process_gpu'
    accelerator(engine == 'gpu' ? 1 : null)
    container 'community.wave.seqera.io/library/python_scvi-tools_pytorch_mudata_pruned:e2eb56eb6c684141'

    ext [
        prefix: { output_prefix ?: id },
        args: { scvitools_multivi_args ?: '' },
    ]

    input:
    record(id: String, engine: String?, nnz: Long?, gex: Path, gex_features: Path?, gex_selected: Path?, atac: Path,
           atac_features: Path?, atac_selected: Path?, scvitools_multivi_args: String?, output_prefix: String?)

    stage:
    stageAs gex, 'gex/*'
    stageAs gex_features, 'gex_features/*'
    stageAs gex_selected, 'gex_selected/*'
    stageAs atac, 'atac/*'
    stageAs atac_features, 'atac_features/*'
    stageAs atac_selected, 'atac_selected/*'

    output:
    record(id: id, embedding: file("${task.ext.prefix}.multivi.h5ad"),
           model: file("${task.ext.prefix}.multivi.model"), summary: file("${task.ext.prefix}.multivi.json"))

    topic:
    record(process: task.process, tool: 'scvi-tools',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('scvi-tools'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    scvitools_multivi.py --gex ${gex} --atac ${atac} --prefix ${task.ext.prefix} \\
        ${gex_features ? "--gex-features ${gex_features}" : ''} \\
        ${gex_selected ? "--gex-selected ${gex_selected}" : ''} \\
        ${atac_features ? "--atac-features ${atac_features}" : ''} \\
        ${atac_selected ? "--atac-selected ${atac_selected}" : ''} \\
        --device ${engine == 'gpu' ? 'gpu' : 'cpu'} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.multivi.h5ad
    mkdir ${task.ext.prefix}.multivi.model
    touch ${task.ext.prefix}.multivi.model/model.pt
    echo '{"step": "multivi", "key": "X_multivi"}' > ${task.ext.prefix}.multivi.json
    """
}
