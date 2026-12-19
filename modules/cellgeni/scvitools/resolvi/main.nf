nextflow.enable.types = true

/*
 * ResolVI (Ergen and Yosef 2026): a variational model of spatial RNA counts, trained with scvi-tools (scvi.external),
 * that explains each cell's counts as its own expression, counts its spatial neighbours spilled into it (segmentation
 * errors) and background; its latent means embed the cell's own expression. Reads the counts in the run's genes:
 * those of `features` (an object whose var_names are kept: the matrix the step before it wrote), or of the mask
 * `selected` (var['selected']), or every gene; they must be non-negative integers. The cells' coordinates are an obsm
 * entry of `adata`, and a cell's spatial neighbours are cells of its own slice. Writes a slim embedding (cell names and
 * obsm['X_resolvi']), the trained model (a folder: model.pt and history.csv) and a JSON summary. One image serves both
 * engines: `engine` gpu gives the task an accelerator and trains on the GPU, failing rather than falling back to the
 * CPU; cpu or null trains on the CPU. `nnz`, the counts object's stored values, is for memory config.
 * Options in scvitools_resolvi_args (per item) or ext.args (users): --counts-key, --spatial-key (spatial),
 * --slice-key (none: one slice; a missing column is one slice), --batch-key (none: no batch; a missing column is one
 * batch), --n-neighbors (10), --n-latent (10), --n-hidden (32), --n-hidden-encoder (128), --n-layers (2),
 * --dropout-rate (0.05), --dispersion gene|gene-batch (gene), --gene-likelihood nb|poisson (nb), --max-epochs (50),
 * --batch-size (512), --lr (0.003), --seed (4).
 */
process SCVITOOLS_RESOLVI {
    tag id
    label 'process_high'
    label 'process_gpu'
    accelerator(engine == 'gpu' ? 1 : null)
    container 'community.wave.seqera.io/library/python_scvi-tools_pytorch_mudata_pruned:e2eb56eb6c684141'

    ext [
        prefix: { output_prefix ?: id },
        args: { scvitools_resolvi_args ?: '' },
    ]

    input:
    record(id: String, engine: String?, nnz: Long?, adata: Path, features: Path?, selected: Path?,
           scvitools_resolvi_args: String?, output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs features, 'features/*'
    stageAs selected, 'selected/*'

    output:
    record(id: id, embedding: file("${task.ext.prefix}.resolvi.h5ad"),
           model: file("${task.ext.prefix}.resolvi.model"), summary: file("${task.ext.prefix}.resolvi.json"))

    topic:
    record(process: task.process, tool: 'scvi-tools',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('scvi-tools'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    scvitools_resolvi.py --adata ${adata} --prefix ${task.ext.prefix} ${features ? "--features ${features}" : ''} \\
        ${selected ? "--selected ${selected}" : ''} --device ${engine == 'gpu' ? 'gpu' : 'cpu'} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.resolvi.h5ad
    mkdir ${task.ext.prefix}.resolvi.model
    touch ${task.ext.prefix}.resolvi.model/model.pt
    echo '{"step": "resolvi", "key": "X_resolvi"}' > ${task.ext.prefix}.resolvi.json
    """
}
