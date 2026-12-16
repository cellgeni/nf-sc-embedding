nextflow.enable.types = true

/*
 * nf-sc-embedding: cell embeddings of scRNA-seq, scATAC-seq and multiome AnnData, per sample or pooled, with
 * hyperparameter grids, UMAP figures and scib-metrics scores.
 * Design, contracts and roadmap: docs/architecture.md
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/flow.md
 */

// IMPORT PLUGINS, SUBWORKFLOWS AND FUNCTIONS
include { paramsHelp; paramsSummaryLog; samplesheetToList; validateParameters } from 'plugin/nf-schema'
include { SC_EMBEDDING } from './workflows/sc_embedding'
include { buildSpecs; entriesFromRows; entriesFromRoutes; resolveEngine } from './workflows/routes'
include { Assembled; Plots; Scores; ScoreTable; Umap } from './workflows/types'

// PARAMETERS: documented in nextflow_schema.json. Parameters that only configuration uses (`outdir`, `publish_mode`
// and the Sanger GPU settings) are declared in nextflow.config.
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

// WORKFLOW
workflow {
    main:
    // Help message
    if (params.help || params.helpFull) {
        exit(0, paramsHelp(
            parameter: !params.help || params.help == 'true' ? null : params.help,
            beforeText: helpBefore(),
            command: 'nextflow run cellgeni/nf-sc-embedding --input samplesheet.csv --rna_routes pca --atac_routes lsi'
        ))
    }

    // Check the parameters against nextflow_schema.json, then the one rule the schema does not express
    validateParameters()
    log.info(paramsSummaryLog())
    if (params.scib && !params.label_key) {
        error('--scib needs --label_key: the obs column with the cell labels that bio-conservation metrics compare')
    }

    // Read the samplesheet, and group its rows into datasets (one per dataset name and modality). Values on the
    // running example (examples/samplesheet.csv with examples/runs.yml; pbmc has two donors, D1 and D2):
    //   rows    7 maps, one per samplesheet row (sampleRows, below), e.g. the 4th:
    //           [id: 'S1', dataset: 'atlas', rna: /data/S1/gex.h5ad, atac: /data/S1/atac.h5ad,
    //            metadata: /data/S1/cells.csv, split_by: null]
    //   groups  8 maps, one per dataset name and modality (datasetGroups, below), e.g.
    //           [name: 'atlas', modality: 'rna', samples: ['S1', 'S2', 'S3'], split_by: null]
    def rows = sampleRows()
    def groups = datasetGroups(rows)

    // Work out the runs, and the baseline run of each modality
    //   specs      8 maps, one per run name: pca, pca_grid-01 ... -04, pca_scaled, lsi, spectral (runSpecs), e.g.
    //              [route: 'rna:pca', run: 'pca_grid-01', datasets: [], steps: ['preprocess', 'pca'], modality: 'rna',
    //               params: [hvg_n_top_genes: '2000', pca_n_comps: '30', ...],
    //               tasks: [preprocess: 'preprocess-01', pca: 'pca-02']]
    //   baselines  [rna: 'pca', atac: 'lsi'] (baselineNames)
    def specs = runSpecs(groups)
    def baselines = baselineNames(specs)
    log.info(specsSummary(specs, groups))

    // Load the samples: each one once, with every file any of its rows names
    // samples: one per sample id (7 rows -> 4: S1, S2, S3, pbmc)
    //   fromList  one item per sampleFiles entry (below): [id, rna, atac, metadata]
    //   map       into a Sample (workflows/types.nf)
    //     field     type     from            example
    //     id        String   r['id']         'S1'
    //     dataset   String   r['id']         'S1': not read downstream; the datasets come from `groups`
    //     rna       Path?    r['rna']        /data/S1/gex.h5ad
    //     atac      Path?    r['atac']       /data/S1/atac.h5ad
    //     metadata  Path?    r['metadata']   /data/S1/cells.csv
    //     split_by  String?  null            the split column travels in `groups`
    samples = channel.fromList(sampleFiles(rows)).map { r ->
        record(
            id: r['id'].toString(),
            dataset: r['id'].toString(),
            rna: r['rna'] as Path?,
            atac: r['atac'] as Path?,
            metadata: r['metadata'] as Path?,
            split_by: null
        )
    }

    // Tool arguments, from the parameters. Values on the running example, run with --scib --label_key celltype:
    //   attach_args  ''                                ADATA_ATTACHOBS: only the options that are set
    //                                (--barcode_delimiter _ gives "--delimiter '_' --sample-column 'sample'")
    //   concat_args  '--join outer'                    ADATA_CONCAT
    //   umap_args    '--n-neighbors 15 --min-dist 0.5 --seed 0'   SCANPY_UMAP
    //   plot_args    "--dpi 150 --counts-key 'X'"      SCANPY_PLOTEMBEDDING
    //   scib_args    "--batch-key 'sample' --label-key 'celltype' --fraction 1.0 --seed 0"   SCIBMETRICS_BENCHMARK
    def attach_args = [
        params.barcode_delimiter
            ? "--delimiter '${params.barcode_delimiter}' --sample-column '${params.batch_key}'"
            : '',

        params.barcode_column != 'obs_names' ? "--barcode-column '${params.barcode_column}'" : '',
        params.allow_dtype_change ? '--allow-dtype-change' : '',
    ].findAll { a -> a }.join(' ')
    def concat_args = "--join ${params.concat_join}"
    def umap_args = "--n-neighbors ${params.umap_n_neighbors} --min-dist ${params.umap_min_dist} --seed ${params.seed}"
    def plot_args = "--dpi ${params.plot_dpi} --counts-key '${params.rna_counts_key}'"
    def scib_args = "--batch-key '${params.batch_key}' --label-key '${params.label_key}' " +
        "--fraction ${params.scib_fraction} --seed ${params.seed}"

    // Compute engines of UMAP and scib-metrics (a route step's engine is a run parameter, resolved in runSpecs).
    // With --engine auto (the default) both are 'gpu'.
    def umap_engine = resolveEngine('umap', params.umap_engine ?: params.engine)
    def scib_engine = resolveEngine('scib', params.scib_engine ?: params.engine)

    // Run main workflow. run: a record of SC_EMBEDDING's channels: run.datasets, run.runs, run.embeddings,
    // run.umaps, run.plots, run.scores, run.tables, run.assembled (workflows/sc_embedding.nf describes each)
    run = SC_EMBEDDING(
        samples,
        groups,
        specs,
        baselines,
        params.cell_metadata,
        params.barcode_delimiter,
        attach_args,
        concat_args,
        params.batch_key,
        params.label_key,
        params.plot,
        params.plot_color,
        plot_args,
        umap_args,
        umap_engine,
        params.scib,
        scib_args,
        scib_engine,
        params.assemble
    )

    // Where each dataset's counts object lives once the run is over: published if the pipeline wrote it
    // locations: one per dataset (9)
    //   map  record(dataset, adata)
    //   field    type    from                                              example
    //   dataset  String  d.id                                              'atlas.rna'
    //   adata    String  produced: <outdir>/<dataset>/<its file name>      '<outdir>/atlas.rna/atlas.rna.h5ad'
    //                    an input used as it is: its own path              ('/data/x.h5ad'; none on the example)
    locations = run.datasets.map { d ->
        record(dataset: d.id, adata: d.produced ? "${workflow.outputDir}/${d.id}/${d.adata.name}" : "${d.adata}")
    }

    publish:
    // Datasets: an object the pipeline wrote is published (adata); an input object is only recorded (input)
    // datasets: one per dataset (9), the columns of datasets.csv
    //   field      type      from                         example
    //   id         String    d.id                         'atlas.rna'
    //   name       String    d.name                       'atlas'
    //   modality   String    d.modality                   'rna'
    //   samples    String    d.samples, ;-separated       'S1;S2;S3'
    //   n_obs      Integer   d.n_obs                      cells
    //   n_batches  Integer   d.n_batches                  3
    //   adata      Path?     d.adata, when produced       atlas.rna.h5ad
    //   input      String?   d.adata's path, otherwise    null (the pipeline wrote all 9 datasets of the example)
    //   summary    Path      d.summary                    atlas.rna.inspect.json
    datasets = run.datasets.map { d ->
        record(
            id: d.id,
            name: d.name,
            modality: d.modality,
            samples: d.samples.join(';'),
            n_obs: d.n_obs,
            n_batches: d.n_batches,
            adata: d.produced ? d.adata : null,
            input: d.produced ? null : "${d.adata}",
            summary: d.summary
        )
    }
    // Embeddings, each with the location of its dataset's counts object
    // embeddings: one per run and dataset (36), the columns of embeddings.csv
    //   join  add adata from locations, matching `dataset` (many runs to one dataset)
    //   map   the published fields, in column order (task is left out)
    //   field      type    from          example
    //   id         String  e.id          'atlas.rna.pca_grid-01'
    //   run        String  e.run         'pca_grid-01'
    //   dataset    String  e.dataset     'atlas.rna'
    //   modality   String  e.modality    'rna'
    //   route      String  e.route       'rna:pca'
    //   key        String  e.key         'X_pca'
    //   embedding  Path    e.embedding   atlas.rna.pca-02.pca.h5ad
    //   summary    Path    e.summary     atlas.rna.pca-02.pca.json
    //   adata      String  locations     '<outdir>/atlas.rna/atlas.rna.h5ad'
    embeddings = run.embeddings.join(locations, by: 'dataset').map { e ->
        record(
            id: e.id,
            run: e.run,
            dataset: e.dataset,
            modality: e.modality,
            route: e.route,
            key: e.key,
            embedding: e.embedding,
            summary: e.summary,
            adata: e.adata
        )
    }
    // runs: one file, runs.csv: one row per run name (8) with every resolved parameter (runsTable, below)
    runs = channel.of(runsTable(specs)).collectFile(name: 'runs.csv')
    // SC_EMBEDDING's channels as they are: umaps (36), plots (9), scores (7), scib (the score tables, 2),
    // assembled (9)
    umaps = run.umaps
    plots = run.plots
    scores = run.scores
    scib = run.tables
    assembled = run.assembled
    // versions: every module sends record(process, tool, version) to the 'versions' topic once per task; unique
    // keeps one of each, e.g. record(process: 'SC_EMBEDDING:EMBED_RNA:SCANPY_PCA', tool: 'scanpy', version: ...)
    versions = channel.topic('versions').unique()
}

// OUTPUTS: where each publish channel's files land under --outdir, and its index file (docs/output.md). Example
// paths are for the run pca_grid-01 on atlas.rna.
output {
    // datasets.csv, and each dataset's files in <dataset>/: atlas.rna/atlas.rna.h5ad, atlas.rna/atlas.rna.inspect.json
    // (a split part keeps its file name: pbmc.D1.rna/D1.h5ad)
    datasets: Channel<Record> {
        path { d -> "${d.id}/" }
        index {
            path 'datasets.csv'
            header true
        }
    }
    // embeddings.csv, and each run's embedding and summary, named after the run: atlas.rna/embeddings/pca_grid-01.h5ad
    // and .json. Runs that share a task get a copy each (pca.h5ad and pca_grid-02.h5ad are the same file).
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
    // runs.csv, at the top
    runs: Channel<Path> {
        path '.'
    }
    // atlas.rna/umap/pca_grid-01.h5ad
    umaps: Channel<Umap> {
        path { u -> u.umap >> "${u.dataset}/umap/${u.run}.h5ad" }
    }
    // every figure of a dataset, in <dataset>/plots/: atlas.rna/plots/pca_grid-01.celltype.png,
    // atlas.rna/plots/compare.celltype.png, ...
    plots: Channel<Plots> {
        path { p -> "${p.dataset}/" }
    }
    // atlas.rna/scib/runs/pca_grid-01.csv
    scores: Channel<Scores> {
        path { s -> s.scores >> "${s.dataset}/scib/runs/${s.run}.csv" }
    }
    // scib.csv, and each table and figure in <dataset>/scib/: atlas.rna/scib/atlas.rna.scib.csv and .svg
    scib: Channel<ScoreTable> {
        path { t -> "${t.dataset}/scib/" }
        index {
            path 'scib.csv'
            header true
        }
    }
    // assembled.csv, and atlas.rna/atlas.rna.assembled.h5ad
    assembled: Channel<Assembled> {
        path { a -> a.assembled >> "${a.dataset}/${a.dataset}.assembled.h5ad" }
        index {
            path 'assembled.csv'
            header true
        }
    }
    // pipeline_info/versions.csv only: columns process, tool, version
    versions {
        index {
            path 'pipeline_info/versions.csv'
            header true
        }
    }
}

// SAMPLESHEET

// Samplesheet rows as maps, in the property order of assets/schema_input.json (samplesheetToList returns that
// order, with empty cells as []). A bare .h5ad or .zarr as --input is a one-row samplesheet.
//
//   samplesheet.csv -> [[id, dataset, rna, atac, metadata, split_by], ...]     an empty dataset takes the id
//
//   e.g. S1,,S1_rna,S1_atac,,      -> [S1,   S1,    S1_rna,   S1_atac, null, null ]
//        S1,atlas,S1_rna,,,        -> [S1,   atlas, S1_rna,   null,    null, null ]
//        S2,atlas,S2_rna,,,        -> [S2,   atlas, S2_rna,   null,    null, null ]
//        pbmc,,pbmc_rna,,,donor    -> [pbmc, pbmc,  pbmc_rna, null,    null, donor]
//        --input data.h5ad         -> [data, data,  data.h5ad, null,   null, null ]     with --input_modality rna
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
//
//   [[id, dataset, rna, atac, metadata, split_by], ...] -> [[id, rna, atac, metadata], ...]     one per id
//
//   e.g. [S1,   S1,    S1_rna,   S1_atac, null, null ] \
//        [S1,   atlas, S1_rna,   null,    null, null ] /  -> [S1,   S1_rna,   S1_atac, null]
//        [S2,   atlas, S2_rna,   null,    null, null ]    -> [S2,   S2_rna,   null,    null]
//        [pbmc, pbmc,  pbmc_rna, null,    null, donor]    -> [pbmc, pbmc_rna, null,    null]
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
//
//   [[id, dataset, rna, atac, metadata, split_by], ...] -> [[name, modality, [id, ...], split_by], ...]
//
//   e.g. [S1,   S1,    S1_rna,   S1_atac, null, null ]    -> [S1,    rna,  [S1],     null ]
//                                                            [S1,    atac, [S1],     null ]
//        [S1,   atlas, S1_rna,   null,    null, null ] \
//        [S2,   atlas, S2_rna,   null,    null, null ] /  -> [atlas, rna,  [S1, S2], null ]
//        [pbmc, pbmc,  pbmc_rna, null,    null, donor]    -> [pbmc,  rna,  [pbmc],   donor]
//
//   split_by is the name of an obs column. ADATA_SPLIT later cuts the object into one dataset per value of it
//   (pbmc.D1, pbmc.D2, ...), so it applies to a dataset of one row only.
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

// RUNS

// The runs: the --runs sheet's, or one per route of --rna_routes and --atac_routes, keeping those that apply to a
// modality of the samplesheet. --scib adds the unintegrated baselines it needs.
//
//   groups, runs sheet or routes -> [[route, run, datasets, steps, modality, params, tasks], ...]
//
//   e.g. RNA groups only, --scib, and --runs with [route: rna:pca, pca_n_comps: [30, 50]] and [route: atac:lsi]
//     entries  [rna:pca, pca_n_comps: [30, 50]]     atac:lsi is dropped: there is no ATAC group
//              [rna:pca, name: pca_baseline]         added by --scib: the PCA entry is a grid, not a plain run
//     -> [rna:pca, pca-01,       ..., [pca_n_comps: 30, ...], [preprocess: preprocess, pca: pca-01]]
//        [rna:pca, pca-02,       ..., [pca_n_comps: 50, ...], [preprocess: preprocess, pca: pca-02]]
//        [rna:pca, pca_baseline, ..., [pca_n_comps: 50, ...], [preprocess: preprocess, pca: pca-02]]
//
//   ... is datasets [], steps [preprocess, pca] and modality rna. Runs whose parameters agree on a step and the
//   steps before it share that step's task: here all three share preprocess, and pca_baseline shares pca-02's PCA.
def runSpecs(groups: List<Map>) -> List<Map> {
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
    return specs
}

// scib-metrics' pcr_comparison needs an unintegrated embedding of every dataset: rna:pca, atac:lsi with default
// parameters, unless a plain run of that route (no grid, every dataset) is already there
//
//   [[route, name?, datasets?, <params>], ...], [modality, ...] -> [[route, name], ...]
//
//   e.g. [rna:pca, pca_n_comps: [30, 50]], [atac:lsi]   with modalities [rna, atac]
//     -> [rna:pca, pca_baseline]                         atac:lsi is already a plain run, so it gets none
def baselineEntries(entries: List<Map>, modalities: List<String>) -> List<Map> {
    def routes = [rna: 'rna:pca', atac: 'atac:lsi']
    return modalities.findAll { m ->
        !entries.any { e -> e['route'] == routes[m] && !e['datasets'] && !(e.values().any { v -> v instanceof List }) }
    }.collect { m -> [route: routes[m], name: "${routes[m].tokenize(':')[1]}_baseline"] }.toList()
}

// The run that serves as each modality's baseline: the first rna:pca or atac:lsi run that applies to every dataset
//
//   [[route, run, datasets, ...], ...] -> [modality: run]
//
//   e.g. [rna:pca, pca, [], ...], [atac:lsi, lsi_wide, [atlas], ...], [atac:lsi, lsi_baseline, [], ...]
//     -> [rna: pca, atac: lsi_baseline]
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

// The runs as a table (runs.csv): one row per run name, its route, the datasets it is limited to and every parameter
//
//   [[route, run, datasets, steps, modality, params, tasks], ...] -> CSV text, parameters in alphabetical order
//
//   e.g. run,route,datasets,steps,...,lsi_n_comps,...,pca_n_comps,...
//        pca-01,rna:pca,,preprocess>pca,...,,...,30,...         a parameter the route does not read is empty
//        lsi_wide,atac:lsi,atlas,lsi,...,100,...,,...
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

// The runs as the log shows them at the start
//
//   [[route, run, datasets, steps, modality, params, tasks], ...], groups -> log text, one line per run
//
//   e.g. 2 run(s) on 4 dataset group(s):
//          pca: rna:pca = preprocess > pca
//          lsi_wide: atac:lsi = lsi (datasets atlas)
def specsSummary(specs: List<Map>, groups: List<Map>) -> String {
    def lines = specs.collect { s ->
        def tasks = (s['tasks'] as Map).values().join(' > ')
        def where = (s['datasets'] as List) ? " (datasets ${(s['datasets'] as List).join(', ')})" : ''
        "  ${s['run']}: ${s['route']} = ${tasks}${where}"
    }
    return "\n${specs.size()} run(s) on ${groups.size()} dataset group(s):\n" + lines.join('\n') + '\n'
}

// HELP MESSAGE: the parameter list itself is generated from nextflow_schema.json by nf-schema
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
