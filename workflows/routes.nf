nextflow.enable.types = true

include { samplesheetToList } from 'plugin/nf-schema'
include { RunSpec } from './types'

/*
 * The route catalogue, the run specs built from it, and each step's arguments (docs/developers/architecture.md, "Routes and
 * runs").
 *
 * A route is a chain of steps. A run spec is one route with one resolved set of parameters, before it meets a
 * dataset. Each step reads the parameters listed in stepParams(); a step's task name is shared by every spec that
 * resolves those parameters, and those of the steps before it, to the same values, so shared steps run once.
 * All parameter values are kept as strings: they only ever reach a command line.
 */

// Steps of each route, in order
def routeSteps() -> Map<String, List<String>> {
    return [
        'gex:pca': ['preprocess', 'pca'],
        'atac:lsi': ['selectfeatures', 'lsi'],
        'atac:spectral': ['selectfeatures', 'spectral'],
    ]
}

// Parameters each step reads. Engine params are resolved to cpu or gpu, so a CPU and a GPU run never share a task.
def stepParams() -> Map<String, List<String>> {
    return [
        preprocess: ['gex_counts_key', 'normalize_target_sum', 'hvg_flavor', 'hvg_n_top_genes', 'hvg_batch_key',
                     'preprocess_engine'],
        pca: ['pca_n_comps', 'pca_scale', 'seed', 'pca_engine'],
        lsi: ['atac_counts_key', 'tfidf_scale_factor', 'lsi_n_comps', 'lsi_drop_first', 'seed', 'lsi_engine'],
        selectfeatures: ['atac_counts_key', 'select_n_features', 'select_filter_lower_quantile',
                         'select_filter_upper_quantile'],
        spectral: ['atac_counts_key', 'spectral_n_comps', 'spectral_distance_metric', 'spectral_sample_size',
                   'spectral_weighted_by_sd', 'seed', 'spectral_engine'],
    ]
}

// Steps whose `auto` engine is the GPU: the ones whose gain is large and grows with the data
def autoGpuSteps() -> List<String> {
    return ['lsi', 'spectral', 'neighbors', 'umap', 'scib']
}

// Steps with a GPU path at all
def gpuSteps() -> List<String> {
    return ['preprocess', 'pca', 'lsi', 'spectral', 'neighbors', 'umap', 'scib']
}

def stringValues(values: Map) -> Map<String, String> {
    def kept = [:]
    values.entrySet().each { e ->
        if (e.value != null && e.value != []) {
            kept = kept + [(e.key.toString()): e.value.toString()]
        }
    }
    return kept
}

/*
 * RUN PLANNING: from the runs sheet to the run specs, worked out once before any task starts. runSpecs() reads the
 * sheet and calls the functions below in order, each with an example:
 *   checkEntry    the route exists and reads every parameter the entry sets
 *   gridPoints    one point per grid combination, named, with every parameter its route reads
 *   checkNames    run names are unique within a modality
 *   withEngines   each step's engine resolved to cpu or gpu
 *   nameTasks     the task of each step: runs that agree on a step and the steps before it share it
 */

// The run specs: one per run name, from the --runs sheet, and with --scib the baseline of each modality the sheet
// has routes for. The baselines are scib's references, not runs of their own: main.nf gives them only to the
// datasets scib scores and publishes none of their outputs. Their names are reserved.
//
//   e.g. --runs [route: gex:pca, name: grid, pca_n_comps: [30, 50]] and [route: atac:lsi], with --scib
//     entries  [route: gex:pca, name: grid, pca_n_comps: [30, 50]], [route: atac:lsi],
//              [route: gex:pca, name: pca_baseline], [route: atac:lsi, name: lsi_baseline]       (baselineRuns)
//     -> RunSpec grid-01       gex:pca   tasks [preprocess: preprocess, pca: pca-01]
//        RunSpec grid-02       gex:pca   tasks [preprocess: preprocess, pca: pca-02]
//        RunSpec lsi           atac:lsi  tasks [selectfeatures: selectfeatures, lsi: lsi]
//        RunSpec pca_baseline  gex:pca   tasks [preprocess: preprocess, pca: pca-02]    50 is the default pca_n_comps
//        RunSpec lsi_baseline  atac:lsi  tasks [selectfeatures: selectfeatures, lsi: lsi]   the same as lsi
def runSpecs(runs: Path, scib: Boolean, engine: String, defaults: Map) -> List<RunSpec> {
    def rows = samplesheetToList(runs, "${moduleDir}/../assets/schema_runs.json")
    def entries = rows.collect { row -> given((row as List)[0] as Map) }.toList()
    entries.each { e -> checkEntry(e) }
    def reserved = entries.collectMany { e -> gridPoints(e, defaults) }
        .collect { p -> "${p['run']}" }.findAll { name -> name in baselineRuns().values() }.toUnique().toList()
    if (reserved) {
        error("Run name ${reserved.join(', ')} is reserved for scib's baseline: give the runs-sheet entry another `name`")
    }
    if (scib) {
        def routed = entries.collect { e -> e['route'].toString().tokenize(':')[0] }.toUnique().toList()
        entries = entries + routed.collect { m -> baselineEntry(m) }.toList()
    }
    def points = entries.collectMany { e -> gridPoints(e, defaults) }.toList()
    checkNames(points)
    return nameTasks(points.collect { p -> withEngines(p, engine) }.toList())
}

// The baselines alone, for a launch that starts from existing embeddings (--embeddings, no runs sheet): with --scib,
// one per modality, with the pipeline's parameters, as runSpecs makes them; main.nf gives each to the datasets scib
// scores of its modality. No run shares their tasks, so they are named after their steps.
//   --scib       -> RunSpec pca_baseline  gex:pca   tasks [preprocess: preprocess, pca: pca]
//                   RunSpec lsi_baseline  atac:lsi  tasks [selectfeatures: selectfeatures, lsi: lsi]
//   no --scib    -> []
def baselineSpecs(scib: Boolean, engine: String, defaults: Map) -> List<RunSpec> {
    if (!scib) {
        return []
    }
    def points = baselineRuns().keySet().collectMany { m -> gridPoints(baselineEntry(m), defaults) }.toList()
    return nameTasks(points.collect { p -> withEngines(p, engine) }.toList())
}

// The unintegrated baseline of each modality, which --scib adds: scib-metrics' PCR comparison scores every run of a
// dataset against it. Its parameters are the pipeline's, so a plain run of the same route shares its tasks.
def baselineRuns() -> Map<String, String> {
    return [gex: 'pca_baseline', atac: 'lsi_baseline']
}

def baselineEntry(modality: String) -> Map {
    def routes = [gex: 'gex:pca', atac: 'atac:lsi']
    return [route: routes[modality], name: baselineRuns()[modality]]
}

// The keys a runs-sheet entry gives (samplesheetToList returns the missing ones as [])
//   [route: gex:pca, name: [], pca_n_comps: [30, 50], seed: []]  ->  [route: gex:pca, pca_n_comps: [30, 50]]
def given(row: Map) -> Map {
    return row.subMap(row.keySet().findAll { k -> row[k] != null && row[k] != [] })
}

// The route exists, and one of its steps reads every parameter the entry sets
//   [route: gex:pca, pca_n_comps: 30]  ->  ok
//   [route: gex:pca, lsi_n_comps: 30]  ->  error: Route gex:pca does not read lsi_n_comps
def checkEntry(entry: Map) {
    def route = entry['route'].toString()
    if (!routeSteps().containsKey(route)) {
        error("Unknown route '${route}': choose from ${routeSteps().keySet().join(', ')}")
    }
    def unused = entry.keySet().findAll { k -> !(k in ['route', 'name', 'datasets']) && !(k in routeParams(route)) }
    if (unused) {
        error("Route ${route} does not read ${unused.join(', ')}")
    }
}

// The parameters a route's steps read, in step order
//   'gex:pca'  ->  [gex_counts_key, normalize_target_sum, ..., preprocess_engine, pca_n_comps, pca_scale, seed,
//                   pca_engine]
def routeParams(route: String) -> List<String> {
    return routeSteps()[route].collectMany { s -> stepParams()[s] }.toUnique().toList()
}

// One point per combination of the entry's list values (`datasets` is a filter, not an axis), named by the entry's
// `name`, or else the route's method, plus -01, -02, ... in a grid. Its values are every parameter the route reads:
// the entry's, else the pipeline's (`defaults`: every step parameter's pipeline-wide value, from main.nf), as strings.
//   [route: gex:pca, name: grid, pca_n_comps: [30, 50]]
//     -> [route: gex:pca, run: grid-01, datasets: [], values: [gex_counts_key: X, ..., pca_n_comps: 30, ...]]
//        [route: gex:pca, run: grid-02, datasets: [], values: [gex_counts_key: X, ..., pca_n_comps: 50, ...]]
//   [route: atac:spectral, datasets: [atlas]]
//     -> [route: atac:spectral, run: spectral, datasets: [atlas], values: [atac_counts_key: X, ...]]
def gridPoints(entry: Map, defaults: Map) -> List<Map> {
    def route = entry['route'].toString()
    def used = routeParams(route)
    def axes = entry.keySet().findAll { k -> k in used && entry[k] instanceof List }.toList()
    def grid = axes.inject([[:]]) { acc, k ->
        acc.collectMany { m -> (entry[k] as List).collect { v -> m + [(k): v] } }.toList()
    }
    def base = entry['name'] ? entry['name'].toString() : route.tokenize(':')[1]
    def pipeline = stringValues(defaults).subMap(used)
    return grid.withIndex().collect { pair ->
        def name = grid.size() > 1 ? "${base}-${pad2((pair[1] as Integer) + 1)}" : base
        def point = entry.subMap(used) + (pair[0] as Map)
        [route: route, run: name, datasets: entry['datasets'] ?: [], values: pipeline + stringValues(point)]
    }.toList()
}

// Run names are unique within a modality: a run's id is <dataset>.<run>, and a dataset has one modality
//   [gex:pca, run: pca], [atac:lsi, run: pca]                    ->  ok
//   [gex:pca, run: pca], [gex:pca, run: pca] (two unnamed entries)  ->  error: Two runs share the name gex:pca
def checkNames(points: List<Map>) {
    def names = points.collect { p -> "${p['route'].toString().tokenize(':')[0]}:${p['run']}" }.toList()
    def repeated = names.findAll { n -> names.findAll { m -> m == n }.size() > 1 }.toUnique().toList()
    if (repeated) {
        error("Two runs share the name ${repeated.join(', ')}: give each runs-sheet entry its own `name`")
    }
}

// Each step's engine, resolved to cpu or gpu: the run's <step>_engine, else --engine (resolveEngine). Engines are
// parameters like any other, so a CPU run and a GPU run never share a task.
//   [route: atac:lsi, values: [..., lsi_engine: auto]], --engine cpu  ->  values [..., lsi_engine: gpu]
//   [route: atac:lsi, values: [...]],                    --engine cpu  ->  values [..., lsi_engine: cpu]
def withEngines(point: Map, engine: String) -> Map {
    def values = point['values'] as Map<String, String>
    routeSteps()[point['route'].toString()].each { s ->
        def key = "${s}_engine"
        if (key in stepParams()[s]) {
            values = values + [(key): resolveEngine(s, values[key] ?: engine)]
        }
    }
    return point + [values: values]
}

// The task of each step of each run. A step's signature is its parameters and those of the steps before it; runs
// with the same signature share the task. A step with one signature among all runs is named after the step, one
// with several <step>-01, -02, ... in order of first appearance.
//   grid-01 [hvg_n_top_genes: 2000, pca_n_comps: 30]  ->  tasks [preprocess: preprocess-01, pca: pca-01]
//   grid-02 [hvg_n_top_genes: 2000, pca_n_comps: 50]  ->  tasks [preprocess: preprocess-01, pca: pca-02]
//   grid-03 [hvg_n_top_genes: 5000, pca_n_comps: 30]  ->  tasks [preprocess: preprocess-02, pca: pca-03]
def nameTasks(points: List<Map>) -> List<RunSpec> {
    def signatures = points.collect { p ->
        stepSignatures(p['route'].toString(), p['values'] as Map<String, String>)
    }.toList()
    def steps = signatures.collectMany { sig -> sig.keySet() }.toUnique().toList()
    def known = steps.inject([:]) { acc, step ->
        acc + [(step): signatures.collect { sig -> sig[step] }.findAll { sig -> sig != null }.toUnique().toList()]
    }
    return points.withIndex().collect { pair ->
        def p = pair[0] as Map
        def tasks = signatures[pair[1] as Integer].entrySet().inject([:]) { acc, e ->
            def options = known[e.key] as List
            acc + [(e.key): options.size() > 1 ? "${e.key}-${pad2(options.indexOf(e.value) + 1)}" : e.key]
        }
        def route = p['route'].toString()
        record(run: p['run'].toString(), route: route, modality: route.tokenize(':')[0],
               datasets: p['datasets'] as List<String>, steps: routeSteps()[route],
               params: p['values'] as Map<String, String>, tasks: tasks as Map<String, String>)
    }.toList()
}

// The signature of each step of a route: the step's parameters and those of the steps before it
//   'gex:pca', [hvg_n_top_genes: 5000, pca_n_comps: 30, ...]
//     -> [preprocess: 'preprocess(gex_counts_key=X,...,hvg_n_top_genes=5000,...)',
//         pca: 'preprocess(...)>pca(pca_n_comps=30,...)']
def stepSignatures(route: String, values: Map<String, String>) -> Map<String, String> {
    def signature = ''
    def signatures = [:]
    routeSteps()[route].each { s ->
        def own = s + '(' + stepParams()[s].collect { k -> "${k}=${values[k] ?: ''}" }.join(',') + ')'
        signature = signature ? "${signature}>${own}" : own
        signatures = signatures + [(s): signature]
    }
    return signatures
}

// An engine request (cpu, gpu or auto) resolved for one step: auto means the GPU for the steps in autoGpuSteps(),
// and a step without a GPU path runs on the CPU
//   resolveEngine('lsi', 'auto')            -> 'gpu'
//   resolveEngine('pca', 'auto')            -> 'cpu'
//   resolveEngine('selectfeatures', 'gpu')  -> 'cpu'
def resolveEngine(step: String, requested: String) -> String {
    if (!(requested in ['cpu', 'gpu', 'auto'])) {
        error("Engine '${requested}' for ${step}: choose cpu, gpu or auto")
    }
    if (!(step in gpuSteps())) {
        return 'cpu'
    }
    if (requested == 'auto') {
        return step in autoGpuSteps() ? 'gpu' : 'cpu'
    }
    return requested
}

// Does a dataset name match one of an entry's glob patterns (an empty list matches everything)
def matchesAny(name: String, patterns: List) -> Boolean {
    if (!patterns) {
        return true
    }
    return patterns.any { p -> name ==~ globToRegex(p.toString()) }
}

def pad2(n: Integer) -> String {
    return n < 10 ? "0${n}" : "${n}"
}

def globToRegex(glob: String) -> String {
    return '^' + glob.replace('.', '\\.').replace('*', '.*').replace('?', '.') + '$'
}

/*
 * Command-line arguments of each step, from a run's resolved parameters
 */
def preprocessArgs(values: Map<String, String>) -> String {
    return [
        "--counts-key '${values['gex_counts_key']}'",
        values['normalize_target_sum'] ? "--target-sum ${values['normalize_target_sum']}" : '',
        "--flavor ${values['hvg_flavor']}",
        "--n-top-genes ${values['hvg_n_top_genes']}",
        values['hvg_batch_key'] ? "--batch-key '${values['hvg_batch_key']}'" : '',
    ].findAll { a -> a }.join(' ')
}

// The kNN graph and the UMAP take the pipeline's parameters, the same for every run (as main.nf passes them)
def neighborsArgs(values: Map<String, String>) -> String {
    return "--n-neighbors ${values['neighbors_n_neighbors']}"
}

def umapArgs(values: Map<String, String>) -> String {
    return "--min-dist ${values['umap_min_dist']} --seed ${values['seed']}"
}

def pcaArgs(values: Map<String, String>) -> String {
    return [
        "--n-comps ${values['pca_n_comps']}",
        values['pca_scale'] == 'true' ? '--scale --scale-max-value 10' : '',
        "--seed ${values['seed']}",
    ].findAll { a -> a }.join(' ')
}

def lsiArgs(values: Map<String, String>) -> String {
    return [
        "--counts-key '${values['atac_counts_key']}'",
        "--scale-factor ${values['tfidf_scale_factor']}",
        "--n-comps ${values['lsi_n_comps']}",
        values['lsi_drop_first'] == 'true' ? '--drop-first' : '',
        "--seed ${values['seed']}",
    ].findAll { a -> a }.join(' ')
}

def selectArgs(values: Map<String, String>) -> String {
    return [
        "--counts-key '${values['atac_counts_key']}'",
        "--n-features ${values['select_n_features']}",
        "--filter-lower-quantile ${values['select_filter_lower_quantile']}",
        "--filter-upper-quantile ${values['select_filter_upper_quantile']}",
    ].join(' ')
}

def spectralArgs(values: Map<String, String>) -> String {
    return [
        "--counts-key '${values['atac_counts_key']}'",
        "--n-comps ${values['spectral_n_comps']}",
        "--distance-metric ${values['spectral_distance_metric']}",
        values['spectral_sample_size'] ? "--sample-size ${values['spectral_sample_size']}" : '',
        values['spectral_weighted_by_sd'] == 'false' ? '--no-weighted-by-sd' : '',
        "--seed ${values['seed']}",
    ].findAll { a -> a }.join(' ')
}
