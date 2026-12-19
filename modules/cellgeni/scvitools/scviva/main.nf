nextflow.enable.types = true

/*
 * scVIVA (Levy et al. 2025): a variational model of each cell's RNA counts together with its spatial niche, trained
 * with scvi-tools (scvi.external): the niche's composition by label and its expression, the mean of the neighbours'
 * scVI embedding per label (`expression`: the slim object of an scVI model trained on the same genes,
 * obsm['X_scvi']). Its latent means embed the cell in its tissue context. Reads the counts in the run's genes: those
 * of `features` (an object whose var_names are kept), or of the mask `selected` (var['selected']), or every gene;
 * they must be non-negative integers. The cells' coordinates are an obsm entry of `adata`, and a cell's niche is its
 * nearest cells of its own slice. Writes a slim embedding (cell names and obsm['X_scviva']), the trained model (a
 * folder: model.pt and history.csv) and a JSON summary. One image serves both engines: `engine` gpu gives the task an
 * accelerator and trains on the GPU, failing rather than falling back to the CPU; cpu or null trains on the CPU.
 * `nnz`, the counts object's stored values, is for memory config.
 * Options in scvitools_scviva_args (per item) or ext.args (users): --counts-key, --label-key (required; cells without
 * one form their own label), --spatial-key (spatial), --slice-key (none: one slice; a missing column is one slice),
 * --batch-key (none: no batch; a missing column is one batch), --k-nn (20), --n-latent (10), --n-hidden (128),
 * --n-layers (1), --dropout-rate (0.1), --gene-likelihood zinb|nb|poisson (poisson), --max-epochs (default:
 * scvi-tools' heuristic), --batch-size (128), --lr (0.001), --seed (4).
 */
process SCVITOOLS_SCVIVA {
    tag id
    label 'process_high'
    label 'process_gpu'
    accelerator(engine == 'gpu' ? 1 : null)
    container 'community.wave.seqera.io/library/python_scvi-tools_pytorch_mudata_pruned:e2eb56eb6c684141'

    ext [
        prefix: { output_prefix ?: id },
        args: { scvitools_scviva_args ?: '' },
    ]

    input:
    record(id: String, engine: String?, nnz: Long?, adata: Path, features: Path?, selected: Path?, expression: Path,
           scvitools_scviva_args: String?, output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs features, 'features/*'
    stageAs selected, 'selected/*'
    stageAs expression, 'expression/*'

    output:
    record(id: id, embedding: file("${task.ext.prefix}.scviva.h5ad"),
           model: file("${task.ext.prefix}.scviva.model"), summary: file("${task.ext.prefix}.scviva.json"))

    topic:
    record(process: task.process, tool: 'scvi-tools',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('scvi-tools'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    scvitools_scviva.py --adata ${adata} --expression ${expression} --prefix ${task.ext.prefix} \\
        ${features ? "--features ${features}" : ''} ${selected ? "--selected ${selected}" : ''} \\
        --device ${engine == 'gpu' ? 'gpu' : 'cpu'} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.scviva.h5ad
    mkdir ${task.ext.prefix}.scviva.model
    touch ${task.ext.prefix}.scviva.model/model.pt
    echo '{"step": "scviva", "key": "X_scviva"}' > ${task.ext.prefix}.scviva.json
    """
}
