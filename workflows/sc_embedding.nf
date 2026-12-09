nextflow.enable.types = true

include { INGEST } from '../subworkflows/local/ingest'
include { DATASETS } from '../subworkflows/local/datasets'
include { EMBED_RNA } from '../subworkflows/local/embed_rna'
include { EMBED_ATAC } from '../subworkflows/local/embed_atac'
include { VISUALISE } from '../subworkflows/local/visualise'
include { EVALUATE } from '../subworkflows/local/evaluate'
include { ANNDATA_ASSEMBLE } from '../modules/cellgeni/anndata/assemble'
include { Sample; Dataset; Run; RunCount; Embedding; Umap; Plots; Scores; ScoreTable; Assembled } from './types'
include { matchesAny } from './routes'

/*
 * Ingest every sample once, build the datasets (single samples, pooled samples, split objects), give each dataset
 * the run specs that apply to it, compute the embeddings, then optionally plot them, score them and assemble one
 * object per dataset (docs/architecture.md, "Pipeline flow").
 */
workflow SC_EMBEDDING {
    take:
    samples: Channel<Sample>
    groups: List<Map>
    specs: List<Map>
    baselines: Map<String, String>
    cell_metadata: Path?
    barcode_delimiter: String?
    attach_args: String
    concat_args: String
    batch_key: String
    label_key: String?
    plot: Boolean
    plot_color: String?
    plot_args: String
    umap_args: String
    umap_engine: String
    scib: Boolean
    scib_args: String
    scib_engine: String
    assemble: Boolean

    main:
    ingest = INGEST(samples, cell_metadata, barcode_delimiter, attach_args)
    inspect_args = "--batch-key '${batch_key}'" + (label_key ? " --label-key '${label_key}'" : '')
    datasets = DATASETS(ingest, groups, batch_key, concat_args, inspect_args)

    runs = datasets.flatMap { d -> runsFor(d, specs) }
    sizes = datasets.map { d -> record(dataset: d.id, n_runs: runsFor(d, specs).size()) }
    rna = EMBED_RNA(runs.filter { r -> r.modality == 'rna' }, datasets.filter { d -> d.modality == 'rna' })
    atac = EMBED_ATAC(runs.filter { r -> r.modality == 'atac' }, datasets.filter { d -> d.modality == 'atac' })
    embeddings = rna.mix(atac)

    vis = VISUALISE(
        embeddings.filter { _e -> plot }, datasets, sizes, umap_args, umap_engine, plot_color, batch_key, label_key,
        plot_args
    )
    ev = EVALUATE(embeddings.filter { _e -> scib }, datasets, sizes, baselines, scib_args, scib_engine)

    // One object per dataset with every run's embedding (obsm X_<run>) and UMAP (obsm X_umap_<run>)
    parts = embeddings.filter { _e -> assemble }
        .map { e -> record(dataset: e.dataset, file: e.embedding, name: e.run) }
        .mix(vis.umaps.filter { _u -> assemble }
            .map { u -> record(dataset: u.dataset, file: u.umap, name: "X_umap_${u.run}") })
    // Each run gives its embedding, and its UMAP when figures are on (groupBy takes the group size in the middle)
    per_dataset = parts.join(sizes, by: 'dataset')
        .map { p -> tuple(p.dataset, p.n_runs * (plot ? 2 : 1), p) }
        .groupBy()
        .map { group ->
            def sorted = group[1].toSorted { p -> p.name }
            record(dataset: "${group[0]}", files: sorted.collect { p -> p.file }.toList(),
                   names: sorted.collect { p -> p.name }.toList())
        }
    assembled = ANNDATA_ASSEMBLE(
        per_dataset.join(datasets.map { d -> record(dataset: d.id, adata: d.adata) }, by: 'dataset')
            .map { p -> record(id: p.dataset, meta: null, adata: p.adata, embeddings: p.files, names: p.names,
                               anndata_assemble_args: null, output_prefix: p.dataset) }
    ).map { a -> record(id: a.id, dataset: a.id, assembled: a.assembled) }

    emit:
    datasets: Channel<Dataset> = datasets
    runs: Channel<Run> = runs
    embeddings: Channel<Embedding> = embeddings
    umaps: Channel<Umap> = vis.umaps
    plots: Channel<Plots> = vis.plots
    scores: Channel<Scores> = ev.scores
    tables: Channel<ScoreTable> = ev.tables
    assembled: Channel<Assembled> = assembled
}

// The runs of one dataset: every spec of its modality whose `datasets` patterns match its name
def runsFor(d: Dataset, specs: List<Map>) -> List<Run> {
    return specs.findAll { s -> s['modality'] == d.modality && matchesAny(d.name, s['datasets'] as List) }
        .collect { s ->
            record(id: "${d.id}.${s['run']}", run: s['run'].toString(), dataset: d.id, modality: d.modality,
                   route: s['route'].toString(), steps: s['steps'] as List<String>,
                   tasks: s['tasks'] as Map<String, String>, params: s['params'] as Map<String, String>)
        }.toList()
}
