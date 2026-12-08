nextflow.enable.types = true

/*
 * nf-sc-embedding: cell embeddings of scRNA-seq, scATAC-seq and multiome AnnData, per sample or pooled, with
 * hyperparameter grids, UMAP figures and scib-metrics scores.
 * Design, contracts and roadmap: docs/architecture.md
 */

include { paramsHelp; paramsSummaryLog; samplesheetToList; validateParameters } from 'plugin/nf-schema'
include { SC_EMBEDDING } from './workflows/sc_embedding'
include { buildSpecs; entriesFromRows; entriesFromRoutes; resolveEngine; routeSteps; stepParams } from './workflows/routes'
include { Assembled; Dataset; Embedding; Plots; Run; Scores; ScoreTable; Umap } from './workflows/types'

// Documented in nextflow_schema.json. Parameters that only configuration uses (`outdir`, `publish_mode` and the
// Sanger GPU settings) are declared in nextflow.config.
params {
    // Input
    input: Path
    input_modality: String = 'rna'
    cell_metadata: Path?
    barcode_column: String = 'obs_names'
    barcode_delimiter: String?
    allow_dtype_change: Boolean = false
    concat_join: String = 'outer'
    rna_counts_key: String = 'X'
    atac_counts_key: String = 'X'
    batch_key: String = 'sample'
    label_key: String?

    // Runs
    rna_routes: String = 'pca'
    atac_routes: String = 'lsi'
    runs: Path?

    // Compute engine
    engine: String = 'auto'
    preprocess_engine: String?
    pca_engine: String?
    lsi_engine: String?
    spectral_engine: String?
    umap_engine: String?
    scib_engine: String?

    // RNA: normalisation, highly variable genes, PCA
    normalize_target_sum: Float = 10000.0
    hvg_flavor: String = 'seurat'
    hvg_n_top_genes: Integer = 2000
    hvg_batch_key: String?
    pca_n_comps: Integer = 50
    pca_scale: Boolean = false

    // ATAC: LSI, feature selection, spectral embedding
    tfidf_scale_factor: Float = 10000.0
    lsi_n_comps: Integer = 50
    lsi_drop_first: Boolean = false
    select_n_features: Integer = 500000
    select_filter_lower_quantile: Float = 0.005
    select_filter_upper_quantile: Float = 0.005
    spectral_n_comps: Integer = 30
    spectral_distance_metric: String = 'cosine'
    spectral_sample_size: Float?
    spectral_weighted_by_sd: Boolean = true
    seed: Integer = 0

    // Figures
    plot: Boolean = true
    plot_color: String?
    plot_dpi: Integer = 150
    umap_n_neighbors: Integer = 15
    umap_min_dist: Float = 0.5

    // scib-metrics
    scib: Boolean = false
    scib_fraction: Float = 1.0

    // One object per dataset with every embedding
    assemble: Boolean = false

    // --help, --help <param>, --helpFull
    help: String?
    helpFull: Boolean = false
}

workflow {
    main:
    if (params.help || params.helpFull) {
        exit(0, paramsHelp(
            parameter: !params.help || params.help == 'true' ? null : params.help,
            beforeText: helpBefore(),
            command: 'nextflow run cellgeni/nf-sc-embedding --input samplesheet.csv --rna_routes pca --atac_routes lsi'
        ))
    }
    validateParameters()
    log.info(paramsSummaryLog())
    if (params.scib && !params.label_key) {
        error('--scib needs --label_key: the obs column with the cell labels that bio-conservation metrics compare')
    }

    def rows = sampleRows()
    def groups = datasetGroups(rows)
    def modalities = groups.collect { g -> g['modality'].toString() }.toUnique().toList()
    def entries = params.runs
        ? entriesFromRows(samplesheetToList(params.runs, "${projectDir}/assets/schema_runs.json"))
        : entriesFromRoutes(params.rna_routes, params.atac_routes)
    entries = entries.findAll { e -> (e['route'].toString().tokenize(':')[0]) in modalities }.toList()
    if (params.scib) {
        entries = entries + baselineEntries(entries, modalities)
    }
    def specs = buildSpecs(entries, params.engine)
    if (!specs) {
        error('No runs: the routes given apply to none of the samplesheet\'s modalities')
    }
    log.info(specsSummary(specs, groups))

    // Ingest once per sample, with every file any of its rows names
    samples = channel.fromList(sampleFiles(rows)).map { r ->
        record(id: r['id'].toString(), dataset: r['id'].toString(), rna: r['rna'] as Path?, atac: r['atac'] as Path?,
               metadata: r['metadata'] as Path?, split_by: null)
    }

    run = SC_EMBEDDING(
        samples, groups, specs, baselineNames(specs),
        params.cell_metadata, params.barcode_delimiter, attachArgs(), "--join ${params.concat_join}",
        params.batch_key, params.label_key,
        params.plot, params.plot_color,
        "--dpi ${params.plot_dpi} --counts-key '${params.rna_counts_key}'",
        "--n-neighbors ${params.umap_n_neighbors} --min-dist ${params.umap_min_dist} --seed ${params.seed}",
        resolveEngine('umap', params.umap_engine ?: params.engine),
        params.scib, scibArgs(), resolveEngine('scib', params.scib_engine ?: params.engine),
        params.assemble
    )

    // Where each dataset's counts object lives once the run is over: published if the pipeline wrote it
    locations = run.datasets.map { d ->
        record(dataset: d.id, adata: d.produced ? "${workflow.outputDir}/${d.id}/${d.adata.name}" : "${d.adata}")
    }

    publish:
    datasets = run.datasets.map { d ->
        record(id: d.id, name: d.name, modality: d.modality, samples: d.samples.join(';'), n_obs: d.n_obs,
               n_batches: d.n_batches, adata: d.produced ? d.adata : null, input: d.produced ? null : "${d.adata}",
               summary: d.summary)
    }
    embeddings = run.embeddings.join(locations, by: 'dataset').map { e ->
        record(id: e.id, run: e.run, dataset: e.dataset, modality: e.modality, route: e.route, key: e.key,
               embedding: e.embedding, summary: e.summary, adata: e.adata)
    }
    runs = channel.of(runsTable(specs)).collectFile(name: 'runs.csv')
    umaps = run.umaps
    plots = run.plots
    scores = run.scores
    scib = run.tables
    assembled = run.assembled
    versions = channel.topic('versions').unique()
}

output {
    datasets: Channel<Record> {
        path { d -> "${d.id}/" }
        index {
            path 'datasets.csv'
            header true
        }
    }
    embeddings: Channel<Record> {
        path { e ->
            e.embedding >> "${e.dataset}/embeddings/${e.run}.h5ad"
            e.summary >> "${e.dataset}/embeddings/${e.run}.json"
        }
        index {
            path 'embeddings.csv'
            header true
        }
    }
    runs: Channel<Path> {
        path '.'
    }
    umaps: Channel<Umap> {
        path { u -> u.umap >> "${u.dataset}/umap/${u.run}.h5ad" }
    }
    plots: Channel<Plots> {
        path { p -> "${p.dataset}/" }
    }
    scores: Channel<Scores> {
        path { s -> s.scores >> "${s.dataset}/scib/runs/${s.run}.csv" }
    }
    scib: Channel<ScoreTable> {
        path { t -> "${t.dataset}/scib/" }
        index {
            path 'scib.csv'
            header true
        }
    }
    assembled: Channel<Assembled> {
        path { a -> a.assembled >> "${a.dataset}/${a.dataset}.assembled.h5ad" }
        index {
            path 'assembled.csv'
            header true
        }
    }
    versions {
        index {
            path 'pipeline_info/versions.csv'
            header true
        }
    }
}

/*
 * Samplesheet rows as maps, in the property order of assets/schema_input.json (samplesheetToList returns that
 * order, with empty cells as []). A bare .h5ad or .zarr as --input is a one-row samplesheet.
 */
def sampleRows() -> List<Map> {
    def input = params.input
    if (input.name.endsWith('.h5ad') || input.name.endsWith('.zarr')) {
        def id = input.name.replaceAll(/\.(h5ad|zarr)$/, '')
        return [[id: id, dataset: id, rna: params.input_modality == 'rna' ? input : null,
                 atac: params.input_modality == 'atac' ? input : null, metadata: null, split_by: null]]
    }
    def rows = samplesheetToList(input, "${projectDir}/assets/schema_input.json").collect { row ->
        def r = row as List
        [id: r[0], dataset: r[1] ?: r[0], rna: r[2] ?: null, atac: r[3] ?: null, metadata: r[4] ?: null,
         split_by: r[5] ?: null]
    }.toList()
    // A sample listed in several datasets is ingested once: the files its rows name must agree. A row may leave a
    // modality out, which keeps that modality of the sample out of the row's dataset.
    rows.groupBy { r -> r['id'] }.entrySet().each { e ->
        ['rna', 'atac', 'metadata'].each { column ->
            def files = e.value.findAll { r -> r[column] }.collect { r -> "${r[column]}" }.toUnique().toList()
            if (files.size() > 1) {
                error("Sample ${e.key} is listed with different ${column} files: ${files.join(', ')}")
            }
        }
    }
    return rows
}

// One entry per sample id with every file any of its rows names
def sampleFiles(rows: List<Map>) -> List<Map> {
    return rows.groupBy { r -> r['id'] }.entrySet().collect { e ->
        def rna = e.value.find { r -> r['rna'] }
        def atac = e.value.find { r -> r['atac'] }
        def metadata = e.value.find { r -> r['metadata'] }
        [id: e.key, rna: rna ? rna['rna'] : null, atac: atac ? atac['atac'] : null,
         metadata: metadata ? metadata['metadata'] : null]
    }.toList()
}

// One group per dataset name and modality: its samples in samplesheet order, and the split column of a single row
def datasetGroups(rows: List<Map>) -> List<Map> {
    def names = rows.collect { r -> r['dataset'].toString() }.toUnique().toList()
    return names.collectMany { name ->
        def members = rows.findAll { r -> r['dataset'].toString() == name }.toList()
        def splits = members.findAll { r -> r['split_by'] }.toList()
        if (splits && members.size() > 1) {
            error("Dataset ${name}: split_by applies to a dataset of one row, but it has ${members.size()}")
        }
        ['rna', 'atac'].findAll { m -> members.any { r -> r[m] } }.collect { m ->
            [name: name, modality: m, samples: members.findAll { r -> r[m] }.collect { r -> r['id'].toString() }.toList(),
             split_by: splits ? splits[0]['split_by'].toString() : null]
        }
    }.toList()
}

// scib-metrics' pcr_comparison needs an unintegrated embedding of every dataset: rna:pca, atac:lsi with default
// parameters, unless a run of that route applying to every dataset is already there
def baselineEntries(entries: List<Map>, modalities: List<String>) -> List<Map> {
    def routes = [rna: 'rna:pca', atac: 'atac:lsi']
    return modalities.findAll { m ->
        !entries.any { e -> e['route'] == routes[m] && !e['datasets'] && !(e.values().any { v -> v instanceof List }) }
    }.collect { m -> [route: routes[m], name: "${routes[m].tokenize(':')[1]}_baseline"] }.toList()
}

def baselineNames(specs: List<Map>) -> Map<String, String> {
    def routes = [rna: 'rna:pca', atac: 'atac:lsi']
    def names = [:]
    routes.entrySet().each { e ->
        def spec = specs.find { s -> s['route'] == e.value && !s['datasets'] }
        if (spec) {
            names = names + [(e.key): spec['run'].toString()]
        }
    }
    return names
}

def attachArgs() -> String {
    return [
        params.barcode_delimiter ? "--delimiter '${params.barcode_delimiter}' --sample-column '${params.batch_key}'" : '',
        params.barcode_column != 'obs_names' ? "--barcode-column '${params.barcode_column}'" : '',
        params.allow_dtype_change ? '--allow-dtype-change' : '',
    ].findAll { a -> a }.join(' ')
}

def scibArgs() -> String {
    return "--batch-key '${params.batch_key}' --label-key '${params.label_key}' --fraction ${params.scib_fraction} --seed ${params.seed}"
}

// The run specs as a table: one row per run name, its route, the datasets it is limited to and every parameter
def runsTable(specs: List<Map>) -> String {
    def keys = specs.collectMany { s -> (s['params'] as Map).keySet() }.toUnique().toSorted().toList()
    def header = (['run', 'route', 'datasets', 'steps'] + keys).join(',')
    def lines = specs.collect { s ->
        def values = s['params'] as Map
        def fixed = ["${s['run']}", "${s['route']}", (s['datasets'] as List).join(';'), (s['steps'] as List).join('>')]
        (fixed + keys.collect { k -> "${values[k] ?: ''}" }.toList()).join(',')
    }.toList()
    return ([header] + lines).join('\n') + '\n'
}

def specsSummary(specs: List<Map>, groups: List<Map>) -> String {
    def lines = specs.collect { s ->
        def tasks = (s['tasks'] as Map).values().join(' > ')
        def where = (s['datasets'] as List) ? " (datasets ${(s['datasets'] as List).join(', ')})" : ''
        "  ${s['run']}: ${s['route']} = ${tasks}${where}"
    }
    return "\n${specs.size()} run(s) on ${groups.size()} dataset group(s):\n" + lines.join('\n') + '\n'
}

def helpBefore() -> String {
    return '''
    ================
    nf-sc-embedding
    ================
    Cell embeddings of scRNA-seq, scATAC-seq and multiome AnnData, per sample or pooled, with UMAP figures and
    scib-metrics scores.

    == samplesheet (comma-separated) ==
    id,dataset,rna,atac,metadata,split_by
    S1,,/path/S1_gex.h5ad,/path/S1_atac.h5ad,,
    S2,,/path/S2/filtered_feature_bc_matrix.h5,,,
    S1,atlas,/path/S1_gex.h5ad,,,
    S2,atlas,/path/S2/filtered_feature_bc_matrix.h5,,,

    Rows with the same `dataset` are pooled into one dataset; without one, a sample is a dataset of its own. rna and
    atac take an .h5ad or .zarr store, a 10x .h5 file or a 10x mtx folder. split_by cuts a one-row dataset into one
    dataset per value of an obs column. A bare .h5ad as --input is a one-row samplesheet (--input_modality).
    '''.stripIndent()
}
