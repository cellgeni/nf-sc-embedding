nextflow.enable.types = true

/*
 * Harmony: corrects a slim embedding (normally a PCA or LSI) for a batch column of the dataset's obs, matched by cell
 * name, and writes a slim embedding: the cell names and obsm['X_harmony']. harmonypy (the C++ port), on CPU;
 * rapidssinglecell/harmony is the GPU module. Every cell needs a batch, and the column two or more values. Options in
 * harmonypy_harmony_args (per item) or ext.args (users): --batch-key (required), --theta (default 2), --max-iter
 * (default 10), --seed (default 4).
 */
process HARMONYPY_HARMONY {
    tag id
    label 'process_medium'
    container 'community.wave.seqera.io/library/python_harmonypy_anndata_pandas:9d58285399213438'

    ext [
        prefix: { output_prefix ?: id },
        args: { harmonypy_harmony_args ?: '' },
    ]

    input:
    record(id: String, adata: Path, embedding: Path, embedding_key: String?, harmonypy_harmony_args: String?,
           output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs embedding, 'embedding/*'

    output:
    record(id: id, embedding: file("${task.ext.prefix}.harmony.h5ad"), summary: file("${task.ext.prefix}.harmony.json"))

    topic:
    record(process: task.process, tool: 'harmonypy',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('harmonypy'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus}
    export PYTHONNOUSERSITE=1
    harmonypy_harmony.py --adata ${adata} --embedding ${embedding} --prefix ${task.ext.prefix} \\
        ${embedding_key ? "--key ${embedding_key}" : ''} --n-jobs ${task.cpus} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.harmony.h5ad
    echo '{"step": "harmony", "key": "X_harmony"}' > ${task.ext.prefix}.harmony.json
    """
}
