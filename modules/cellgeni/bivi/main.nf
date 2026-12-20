nextflow.enable.types = true

/*
 * biVI (Carilli et al. 2024): a variational autoencoder of each gene's unspliced and spliced counts, whose decoder
 * gives the parameters of a model of transcription, splicing and degradation (bursty, extrinsic or constitutive), and
 * whose latent means are the embedding; given a batch column, its decoder models the batch. Built on scvi-tools.
 * Reads the unspliced and spliced counts (layers of the counts object, several summed when joined by commas) in the
 * run's genes: those of `features` (an object whose var_names are kept: the matrix the step before it wrote), or of
 * the mask `selected` (var['selected']), or every gene; they must be non-negative integers. Writes a slim embedding
 * (cell names and obsm['X_bivi']), the trained model (a folder: model.pt and history.csv) and a JSON summary. One
 * image serves both engines: `engine` gpu gives the task an accelerator and trains on the GPU, failing rather than
 * falling back to the CPU; cpu or null trains on the CPU. `nnz`, the counts object's stored values, is for memory
 * config. Options in bivi_args (per item) or ext.args (users): --spliced-key (layers/spliced), --unspliced-key
 * (layers/unspliced), --mode bursty|extrinsic|constitutive (bursty), --batch-key (none: no batch; a missing column is
 * one batch), --n-latent (10), --n-hidden (128), --n-layers (3), --dropout-rate (0.1), --max-epochs (default:
 * scvi-tools' heuristic), --batch-size (128), --lr (0.001), --seed (4).
 */
process BIVI {
    tag id
    label 'process_high'
    label 'process_gpu'
    accelerator(engine == 'gpu' ? 1 : null)
    container 'quay.io/cellgeni/bivi:8e4b6c9'

    ext [
        prefix: { output_prefix ?: id },
        args: { bivi_args ?: '' },
    ]

    input:
    record(id: String, engine: String?, nnz: Long?, adata: Path, features: Path?, selected: Path?, bivi_args: String?,
           output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs features, 'features/*'
    stageAs selected, 'selected/*'

    output:
    record(id: id, embedding: file("${task.ext.prefix}.bivi.h5ad"), model: file("${task.ext.prefix}.bivi.model"),
           summary: file("${task.ext.prefix}.bivi.json"))

    topic:
    record(process: task.process, tool: 'biVI',
           version: eval("python3 -c \"import importlib.metadata as m, json; d = m.distribution('BIVI'); print(d.version + '+' + json.loads(d.read_text('direct_url.json'))['vcs_info']['commit_id'][:7])\"")) >> 'versions'
    record(process: task.process, tool: 'scvi-tools',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('scvi-tools'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    bivi.py --adata ${adata} --prefix ${task.ext.prefix} ${features ? "--features ${features}" : ''} \\
        ${selected ? "--selected ${selected}" : ''} --device ${engine == 'gpu' ? 'gpu' : 'cpu'} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.bivi.h5ad
    mkdir ${task.ext.prefix}.bivi.model
    touch ${task.ext.prefix}.bivi.model/model.pt
    echo '{"step": "bivi", "key": "X_bivi"}' > ${task.ext.prefix}.bivi.json
    """
}
