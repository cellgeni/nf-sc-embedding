nextflow.enable.types = true

/*
 * scVI (Lopez et al. 2018): a variational autoencoder of RNA counts, trained with scvi-tools, whose latent means are
 * the embedding; given a batch column, its decoder models the batch. Reads the counts in the run's genes: those of
 * `features` (an object whose var_names are kept: the matrix the step before it wrote), or of the mask `selected`
 * (var['selected']), or every gene; they must be non-negative integers. Writes a slim embedding (cell names and
 * obsm['X_scvi']), the trained model (a folder: model.pt and history.csv) and a JSON summary. One image serves both
 * engines: `engine` gpu gives the task an accelerator and trains on the GPU, failing rather than falling back to the
 * CPU; cpu or null trains on the CPU. `nnz`, the counts object's stored values, is for memory config.
 * Options in scvitools_scvi_args (per item) or ext.args (users): --counts-key, --batch-key (none: no batch; a
 * missing column is one batch), --categorical-covariate-keys and --continuous-covariate-keys (obs columns joined by
 * commas), --n-latent (10), --n-hidden (128), --n-layers (1), --dropout-rate (0.1), --gene-likelihood
 * zinb|nb|poisson (zinb), --max-epochs (default: scvi-tools' heuristic), --batch-size (128), --lr (0.001), --seed
 * (4).
 */
process SCVITOOLS_SCVI {
    tag id
    label 'process_high'
    label 'process_gpu'
    accelerator(engine == 'gpu' ? 1 : null)
    container 'community.wave.seqera.io/library/python_scvi-tools_pytorch_mudata_pruned:e2eb56eb6c684141'

    ext [
        prefix: { output_prefix ?: id },
        args: { scvitools_scvi_args ?: '' },
    ]

    input:
    record(id: String, engine: String?, nnz: Long?, adata: Path, features: Path?, selected: Path?,
           scvitools_scvi_args: String?, output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs features, 'features/*'
    stageAs selected, 'selected/*'

    output:
    record(id: id, embedding: file("${task.ext.prefix}.scvi.h5ad"), model: file("${task.ext.prefix}.scvi.model"),
           summary: file("${task.ext.prefix}.scvi.json"))

    topic:
    record(process: task.process, tool: 'scvi-tools',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('scvi-tools'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    scvitools_scvi.py --adata ${adata} --prefix ${task.ext.prefix} ${features ? "--features ${features}" : ''} \\
        ${selected ? "--selected ${selected}" : ''} --device ${engine == 'gpu' ? 'gpu' : 'cpu'} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.scvi.h5ad
    mkdir ${task.ext.prefix}.scvi.model
    touch ${task.ext.prefix}.scvi.model/model.pt
    echo '{"step": "scvi", "key": "X_scvi"}' > ${task.ext.prefix}.scvi.json
    """
}
