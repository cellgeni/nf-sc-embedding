nextflow.enable.types = true

/*
 * BANKSY (Singhal et al. 2024): each cell's expression beside the mean expression of its spatial neighbours and a
 * gradient of it across them, each block z-scored and weighted by lambda (the neighbourhood's share), then principal
 * components of the whole, into a slim embedding: cell names and obsm['X_banksy']. pybanksy, on CPU. The matrix is
 * `adata`'s (normally the log-normalised genes of the step before it), limited to the mask `selected`
 * (var['selected']) when given; the cells' coordinates and slices come from `coordinates` (the counts object),
 * aligned by cell name, and a cell's neighbours are cells of its own slice. Its matrices are dense: memory grows with
 * cells x genes. `nnz`, the matrix's stored values, is for memory config.
 * Options in pybanksy_banksy_args (per item) or ext.args (users): --matrix-key (X), --spatial-key (spatial),
 * --slice-key (none: one slice; a missing column is one slice), --lambda (0.2), --k-geom (15), --max-m (1),
 * --nbr-weight-decay scaled_gaussian|reciprocal|uniform|ranked (scaled_gaussian), --n-comps (20), --seed (4).
 */
process PYBANKSY_BANKSY {
    tag id
    label 'process_medium'
    container 'community.wave.seqera.io/library/python_pybanksy_scanpy_anndata_pandas:9967fc91c60220f2'

    ext [
        prefix: { output_prefix ?: id },
        args: { pybanksy_banksy_args ?: '' },
    ]

    input:
    record(id: String, nnz: Long?, adata: Path, selected: Path?, coordinates: Path, pybanksy_banksy_args: String?,
           output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs selected, 'selected/*'
    stageAs coordinates, 'coordinates/*'

    output:
    record(id: id, embedding: file("${task.ext.prefix}.banksy.h5ad"), summary: file("${task.ext.prefix}.banksy.json"))

    topic:
    record(process: task.process, tool: 'pybanksy',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('pybanksy'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    pybanksy_banksy.py --adata ${adata} --coordinates ${coordinates} --prefix ${task.ext.prefix} \\
        ${selected ? "--selected ${selected}" : ''} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.banksy.h5ad
    echo '{"step": "banksy", "key": "X_banksy"}' > ${task.ext.prefix}.banksy.json
    """
}
