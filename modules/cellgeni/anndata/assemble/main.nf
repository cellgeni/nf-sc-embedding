nextflow.enable.types = true

/*
 * A dataset object with every run's embedding written into obsm, matched by cell name, and listings of its entries.
 * `embeddings`, `names`, `keys`, `targets`, `fields` and `groups` (the last four optional) are in the same order. An
 * entry is the obsm entry `keys` names in its object (by default its first one), written as obsm[<target>] (by default
 * X_<name>; a name that starts with X_ is used as it is), replacing, with a warning, an entry the dataset object
 * already has. The key `obsp` marks a kNN graph (obsp connectivities and distances): it is aligned to the dataset's
 * cells and written only as arrays, never in the object. The object is a copy of the dataset object, or with `--slim`
 * its obs and obsm only.
 *
 * Each group gets a CSV and a JSON listing its entries, `<prefix>.<group>.csv` (without groups, `<prefix>.csv`), with
 * each entry's `fields` (name=value pairs joined by ';') as columns and its step `summaries` in the JSON:
 * `summary_names` gives each summary's entry (`<group>/<name>` with groups), so an entry has any number of them;
 * without it, there is one per entry. With `--arrays`, `<prefix>.arrays/` holds `obs_names.txt` and each entry in that
 * cell order, by group: `<group>/<name>.npy`, or a graph's `<group>/<name>.connectivities.npz` and
 * `<group>/<name>.distances.npz` (without groups, `<target>.npy` and `<name>.*.npz`).
 */
process ANNDATA_ASSEMBLE {
    tag id
    label 'process_medium'
    container 'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    ext [
        prefix: { output_prefix ?: id },
        args: { anndata_assemble_args ?: '' },
    ]

    input:
    record(id: String, adata: Path, embeddings: List<Path>, names: List<String>, keys: List<String>?,
           targets: List<String>?, fields: List<String>?, groups: List<String>?, summaries: List<Path>?,
           summary_names: List<String>?, anndata_assemble_args: String?, output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs embeddings, 'embedding*/*'
    stageAs summaries, 'summary*/*'

    output:
    record(id: id, assembled: file("${task.ext.prefix}.h5ad"), listings: files("${task.ext.prefix}*.json"),
           tables: files("${task.ext.prefix}*.csv"), arrays: file("${task.ext.prefix}.arrays", optional: true))

    topic:
    record(process: task.process, tool: 'anndata',
           version: eval("python3 -c \"import importlib.metadata as m; print(m.version('anndata'))\"")) >> 'versions'

    script:
    def quoted = fields ? fields.collect { f -> "'" + f.replace("'", "'\\''") + "'" }.toList() : []
    """
    cache=\${TMPDIR:-/tmp}/nxf-\$(id -u)  # per user: LSF may set TMPDIR=/tmp, shared with every user (a /tmp/numba may be theirs)
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    anndata_assemble.py --adata ${adata} --embeddings ${embeddings.join(' ')} --names ${names.join(' ')} \\
        ${keys ? "--keys ${keys.join(' ')}" : ''} ${targets ? "--targets ${targets.join(' ')}" : ''} \\
        ${quoted ? "--fields ${quoted.join(' ')}" : ''} ${groups ? "--groups ${groups.join(' ')}" : ''} \\
        ${summaries ? "--summaries ${summaries.join(' ')}" : ''} \\
        ${summary_names ? "--summary-names ${summary_names.join(' ')}" : ''} \\
        --prefix ${task.ext.prefix} ${task.ext.args}
    """

    stub:
    def stems = groups ? groups.toUnique().collect { g -> "${task.ext.prefix}.${g}" }.toList() : ["${task.ext.prefix}"]
    def arrays = (0..<names.size()).collectMany { i ->
        def dir = groups ? "${task.ext.prefix}.arrays/${groups[i]}" : "${task.ext.prefix}.arrays"
        def name = names[i]
        def target = targets ? targets[i] : (name.startsWith('X_') ? name : "X_${name}")
        keys && keys[i] == 'obsp' ? ["${dir}/${name}.connectivities.npz", "${dir}/${name}.distances.npz"]
            : [groups ? "${dir}/${name}.npy" : "${dir}/${target}.npy"]
    }
    """
    touch ${task.ext.prefix}.h5ad ${stems.collect { s -> "${s}.json ${s}.csv" }.join(' ')}
    if [[ " ${task.ext.args} " == *" --arrays "* ]]; then
        for f in ${task.ext.prefix}.arrays/obs_names.txt ${arrays.join(' ')}; do
            mkdir -p \$(dirname \$f)
            touch \$f
        done
    fi
    """
}
