nextflow.enable.types = true

/*
 * PeakVI (Ashuach et al. 2022): a variational autoencoder of ATAC peak accessibility (each count read as open or
 * closed), trained with scvi-tools, whose latent means are the embedding; given a batch column, its decoder models
 * the batch. Reads the counts in the run's peaks: those of `features` (an object whose var_names are kept: the matrix
 * the step before it wrote), or of the mask `selected` (var['selected']), or every peak; they must be non-negative
 * integers. Writes a slim embedding (cell names and obsm['X_peakvi']), the trained model (a folder: model.pt and
 * history.csv) and a JSON summary. One image serves both engines: `engine` gpu gives the task an accelerator and
 * trains on the GPU, failing rather than falling back to the CPU; cpu or null trains on the CPU. `nnz`, the counts
 * object's stored values, is for memory config.
 * Options in scvitools_peakvi_args (per item) or ext.args (users): --counts-key, --batch-key (none: no batch; a
 * missing column is one batch), --n-hidden (default sqrt(peaks)), --n-latent (default sqrt(n_hidden)), --max-epochs
 * (500; training stops early when the validation loss stops improving), --seed (4).
 */
process SCVITOOLS_PEAKVI {
    tag id
    label 'process_high'
    label 'process_gpu'
    accelerator(engine == 'gpu' ? 1 : null)
    container 'community.wave.seqera.io/library/python_scvi-tools_pytorch_mudata_pruned:e2eb56eb6c684141'

    ext [
        prefix: { output_prefix ?: id },
        args: { scvitools_peakvi_args ?: '' },
    ]

    input:
    record(id: String, engine: String?, nnz: Long?, adata: Path, features: Path?, selected: Path?,
           scvitools_peakvi_args: String?, output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs features, 'features/*'
    stageAs selected, 'selected/*'

    output:
    record(id: id, embedding: file("${task.ext.prefix}.peakvi.h5ad"),
           model: file("${task.ext.prefix}.peakvi.model"), summary: file("${task.ext.prefix}.peakvi.json"))

    topic:
    record(process: task.process, tool: 'scvi-tools',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('scvi-tools'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    scvitools_peakvi.py --adata ${adata} --prefix ${task.ext.prefix} ${features ? "--features ${features}" : ''} \\
        ${selected ? "--selected ${selected}" : ''} --device ${engine == 'gpu' ? 'gpu' : 'cpu'} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.peakvi.h5ad
    mkdir ${task.ext.prefix}.peakvi.model
    touch ${task.ext.prefix}.peakvi.model/model.pt
    echo '{"step": "peakvi", "key": "X_peakvi"}' > ${task.ext.prefix}.peakvi.json
    """
}
