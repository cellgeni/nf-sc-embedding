nextflow.enable.types = true

/*
 * Summarise an AnnData store without loading its matrices: cells, features, the stored values of its largest matrix
 * (nnz, which memory requests can be sized by), the value counts of a batch and a label column, the number of
 * distinct labels among the cells with one (n_labels, 0 without the column), and the number of columns of the cells'
 * coordinates (n_spatial_dims, 0 without them), and its cells-by-features matrices (elements: X, raw/X and
 * layers/<name>, joined by commas). Fails on duplicate cell names. Options in anndata_inspect_args (per
 * item) or ext.args (users): --batch-key, --label-key, --spatial-key (an obsm key).
 */
process ANNDATA_INSPECT {
    tag id
    label 'process_single'
    container 'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    ext [
        prefix: { output_prefix ?: id },
        args: { anndata_inspect_args ?: '' },
    ]

    input:
    record(id: String, adata: Path, anndata_inspect_args: String?, output_prefix: String?)

    output:
    record(
        id: id,
        summary: file("${task.ext.prefix}.inspect.json"),
        n_obs: eval('cat n_obs.txt'),
        n_batches: eval('cat n_batches.txt'),
        n_labels: eval('cat n_labels.txt'),
        nnz: eval('cat nnz.txt'),
        n_spatial_dims: eval('cat n_spatial_dims.txt'),
        elements: eval('cat elements.txt')
    )

    topic:
    record(process: task.process, tool: 'anndata',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('anndata'))\"")) >> 'versions'

    script:
    """
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    anndata_inspect.py --adata ${adata} --prefix ${task.ext.prefix} ${task.ext.args}
    """

    stub:
    """
    echo '{"n_obs": 100, "n_batches": 2, "n_labels": 2, "nnz": 1000}' > ${task.ext.prefix}.inspect.json
    echo 100 > n_obs.txt
    echo 2 > n_batches.txt
    echo 2 > n_labels.txt
    echo 1000 > nnz.txt
    # two coordinates, so that a stub run of spatial routes passes the pipeline's check for them,
    echo 2 > n_spatial_dims.txt
    # and spliced and unspliced counts, for the pipeline's check of the routes that read them
    echo X,layers/ambiguous,layers/spliced,layers/unspliced > elements.txt
    """
}
