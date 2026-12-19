nextflow.enable.types = true

/*
 * scANVI (Xu et al. 2021): scVI with cell-type labels, trained with scvi-tools from a trained scVI model (`model`, the
 * folder SCVITOOLS_SCVI writes), so cells of the same label meet in its latent space; cells without a label are kept,
 * unlabelled, and predicted. Reads the counts the scVI model was trained on: the same object, genes (`features` or
 * `selected`) and counts key. Writes a slim embedding (cell names and obsm['X_scanvi']), the trained model (a
 * folder: model.pt and history.csv) and a JSON summary with the share of labelled cells predicted as labelled. One
 * image serves both engines: `engine` gpu gives the task an accelerator and trains on the GPU, failing rather than
 * falling back to the CPU; cpu or null trains on the CPU. `nnz`, the counts object's stored values, is for memory
 * config.
 * Options in scvitools_scanvi_args (per item) or ext.args (users): --counts-key, --label-key (required), --max-epochs
 * (default: scvi-tools' default for a pretrained model), --seed (4).
 */
process SCVITOOLS_SCANVI {
    tag id
    label 'process_high'
    label 'process_gpu'
    accelerator(engine == 'gpu' ? 1 : null)
    container 'community.wave.seqera.io/library/python_scvi-tools_pytorch_mudata_pruned:e2eb56eb6c684141'

    ext [
        prefix: { output_prefix ?: id },
        args: { scvitools_scanvi_args ?: '' },
    ]

    input:
    record(id: String, engine: String?, nnz: Long?, adata: Path, features: Path?, selected: Path?, model: Path,
           scvitools_scanvi_args: String?, output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs features, 'features/*'
    stageAs selected, 'selected/*'
    stageAs model, 'scvi/*'

    output:
    record(id: id, embedding: file("${task.ext.prefix}.scanvi.h5ad"),
           model: file("${task.ext.prefix}.scanvi.model"), summary: file("${task.ext.prefix}.scanvi.json"))

    topic:
    record(process: task.process, tool: 'scvi-tools',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('scvi-tools'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    scvitools_scanvi.py --adata ${adata} --model ${model} --prefix ${task.ext.prefix} \\
        ${features ? "--features ${features}" : ''} ${selected ? "--selected ${selected}" : ''} \\
        --device ${engine == 'gpu' ? 'gpu' : 'cpu'} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.scanvi.h5ad
    mkdir ${task.ext.prefix}.scanvi.model
    touch ${task.ext.prefix}.scanvi.model/model.pt
    echo '{"step": "scanvi", "key": "X_scanvi"}' > ${task.ext.prefix}.scanvi.json
    """
}
