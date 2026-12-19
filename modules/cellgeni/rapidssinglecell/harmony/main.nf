nextflow.enable.types = true

/*
 * Harmony: corrects a slim embedding (normally a PCA or LSI) for a batch column of the dataset's obs, matched by cell
 * name, on a GPU, and writes a slim embedding: the cell names and obsm['X_harmony']. rapids-singlecell's
 * harmony_integrate (flavour harmony2); harmonypy/harmony is the CPU module, with the same options and outputs. Every
 * cell needs a batch, and the column two or more values. Options in rapidssinglecell_harmony_args (per item) or
 * ext.args (users): --batch-key (required), --theta (default 2), --max-iter (default 10), --seed (default 4).
 */
process RAPIDSSINGLECELL_HARMONY {
    tag id
    label 'process_medium'
    label 'process_gpu'
    accelerator 1
    container 'quay.io/cellgeni/rapids-singlecell:0.18.1'

    ext [
        prefix: { output_prefix ?: id },
        args: { rapidssinglecell_harmony_args ?: '' },
    ]

    input:
    record(id: String, adata: Path, embedding: Path, embedding_key: String?, rapidssinglecell_harmony_args: String?,
           output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs embedding, 'embedding/*'

    output:
    record(id: id, embedding: file("${task.ext.prefix}.harmony.h5ad"), summary: file("${task.ext.prefix}.harmony.json"))

    topic:
    record(process: task.process, tool: 'rapids-singlecell',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('rapids-singlecell-cu12'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    rapidssinglecell_harmony.py --adata ${adata} --embedding ${embedding} --prefix ${task.ext.prefix} \\
        ${embedding_key ? "--key ${embedding_key}" : ''} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.harmony.h5ad
    echo '{"step": "harmony", "key": "X_harmony"}' > ${task.ext.prefix}.harmony.json
    """
}
