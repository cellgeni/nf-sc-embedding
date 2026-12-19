nextflow.enable.types = true

/*
 * WNN (weighted nearest neighbours, Hao et al. 2021): one kNN graph of a multiome dataset's cells from an RNA and an
 * ATAC embedding (slim objects, matched by cell name, each scaled to unit length per cell as Seurat does), each
 * cell's neighbours weighted by how well each modality predicts its neighbourhood (muon's pp.neighbors), and the
 * graph's spectral embedding. Writes a slim embedding (cell
 * names, obsm['X_wnn'], obs gex_weight and atac_weight), the graph (obsp connectivities and distances, without each
 * cell's link to itself) and a JSON summary; cells follow the gex object's order. muon, on CPU. Options in
 * muon_wnn_args (per item) or ext.args (users): --gex-key and --atac-key (default: each object's first obsm entry),
 * --n-neighbors (default 15), --n-comps (default 30), --seed (default 4).
 */
process MUON_WNN {
    tag id
    label 'process_medium'
    container 'community.wave.seqera.io/library/python_muon_mudata_mofapy2_pruned:f1639873f9bbbdff'

    ext [
        prefix: { output_prefix ?: id },
        args: { muon_wnn_args ?: '' },
    ]

    input:
    record(id: String, gex: Path, atac: Path, muon_wnn_args: String?, output_prefix: String?)

    stage:
    stageAs gex, 'gex/*'
    stageAs atac, 'atac/*'

    output:
    record(id: id, embedding: file("${task.ext.prefix}.wnn.h5ad"), graph: file("${task.ext.prefix}.wnn.neighbors.h5ad"),
           summary: file("${task.ext.prefix}.wnn.json"))

    topic:
    record(process: task.process, tool: 'muon',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('muon'))\"")) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    muon_wnn.py --gex ${gex} --atac ${atac} --prefix ${task.ext.prefix} ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.wnn.h5ad ${task.ext.prefix}.wnn.neighbors.h5ad
    echo '{"step": "wnn", "key": "X_wnn"}' > ${task.ext.prefix}.wnn.json
    """
}
