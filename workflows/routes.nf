nextflow.enable.types = true

/*
 * The route catalogue and the run specs built from it (docs/architecture.md, "Routes and runs").
 *
 * A route is a chain of steps. A run spec is one route with one resolved set of parameters, before it meets a
 * dataset. Each step reads the parameters listed in stepParams(); a step's task name is shared by every spec that
 * resolves those parameters, and those of the steps before it, to the same values, so shared steps run once.
 * All parameter values are kept as strings: they only ever reach a command line.
 */

// Steps of each route, in order
def routeSteps() -> Map<String, List<String>> {
    return [
        'rna:pca': ['preprocess', 'pca'],
        'atac:lsi': ['lsi'],
        'atac:spectral': ['selectfeatures', 'spectral'],
    ]
}

// Parameters each step reads. Engine params are resolved to cpu or gpu, so a CPU and a GPU run never share a task.
def stepParams() -> Map<String, List<String>> {
    return [
        preprocess: ['rna_counts_key', 'normalize_target_sum', 'hvg_flavor', 'hvg_n_top_genes', 'hvg_batch_key',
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
    return ['lsi', 'spectral', 'umap', 'scib']
}

// Steps with a GPU path at all
def gpuSteps() -> List<String> {
    return ['preprocess', 'pca', 'lsi', 'spectral', 'umap', 'scib']
}

// Fields of the runs sheet, in the property order of assets/schema_runs.json (samplesheetToList returns rows in it)
def runsSheetFields() -> List<String> {
    return ['route', 'name', 'datasets', 'rna_counts_key', 'normalize_target_sum', 'hvg_flavor', 'hvg_n_top_genes',
            'hvg_batch_key', 'preprocess_engine', 'pca_n_comps', 'pca_scale', 'pca_engine', 'atac_counts_key',
            'tfidf_scale_factor', 'lsi_n_comps', 'lsi_drop_first', 'lsi_engine', 'select_n_features',
            'select_filter_lower_quantile', 'select_filter_upper_quantile', 'spectral_n_comps',
            'spectral_distance_metric', 'spectral_sample_size', 'spectral_weighted_by_sd', 'spectral_engine', 'seed']
}

// The pipeline-wide value of every step parameter; unset ones are left out
def stepDefaults() -> Map<String, String> {
    def values = [
        rna_counts_key: params.rna_counts_key,
        normalize_target_sum: params.normalize_target_sum,
        hvg_flavor: params.hvg_flavor,
        hvg_n_top_genes: params.hvg_n_top_genes,
        hvg_batch_key: params.hvg_batch_key,
        preprocess_engine: params.preprocess_engine,
        pca_n_comps: params.pca_n_comps,
        pca_scale: params.pca_scale,
        pca_engine: params.pca_engine,
        atac_counts_key: params.atac_counts_key,
        tfidf_scale_factor: params.tfidf_scale_factor,
        lsi_n_comps: params.lsi_n_comps,
        lsi_drop_first: params.lsi_drop_first,
        lsi_engine: params.lsi_engine,
        select_n_features: params.select_n_features,
        select_filter_lower_quantile: params.select_filter_lower_quantile,
        select_filter_upper_quantile: params.select_filter_upper_quantile,
        spectral_n_comps: params.spectral_n_comps,
        spectral_distance_metric: params.spectral_distance_metric,
        spectral_sample_size: params.spectral_sample_size,
        spectral_weighted_by_sd: params.spectral_weighted_by_sd,
        spectral_engine: params.spectral_engine,
        seed: params.seed,
    ]
    return stringValues(values)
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

// The unintegrated baseline run of each modality, which --scib adds: scib-metrics' PCR comparison scores every run
// of a dataset against it. Its parameters are the pipeline's, so a plain run of the same route shares its tasks.
def baselineRuns() -> Map<String, String> {
    return [rna: 'pca_baseline', atac: 'lsi_baseline']
}

/*
 * Runs sheet entries, from the `--runs` rows. An entry is a map: route, optional name and datasets (glob patterns),
 * and step parameters whose list values are grid axes.
 */
def entriesFromRows(rows: List) -> List<Map> {
    def fields = runsSheetFields()
    return rows.collect { row ->
        def entry = [:]
        fields.withIndex().each { pair ->
            def value = (row as List)[pair[1] as Integer]
            if (value != null && value != []) {
                entry = entry + [(pair[0]): value]
            }
        }
        entry
    }.toList()
}

// The cartesian product of an entry's list values; `datasets` is a filter, not an axis
def expandEntry(entry: Map) -> List<Map> {
    def axes = entry.entrySet().findAll { e -> e.value instanceof List && e.key != 'datasets' }.toList()
    def axisKeys = axes.collect { e -> e.key }.toList()
    def fixed = entry.subMap(entry.keySet().findAll { k -> !(k in axisKeys) })
    def grid = axes.inject([[:]]) { acc, axis ->
        acc.collectMany { m -> (axis.value as List).collect { v -> m + [(axis.key): v] } }.toList()
    }
    return grid.collect { m -> fixed + m }.toList()
}

/*
 * Run specs from entries: one spec per grid point, with its resolved parameters, the datasets it applies to and
 * the task name of each step. Errors stop the run before any work starts.
 */
def buildSpecs(entries: List<Map>, engine: String) -> List<Map> {
    def catalogue = routeSteps()
    def stepKeys = stepParams()
    def defaults = stepDefaults()
    def points = entries.collectMany { entry ->
        def route = entry['route'].toString()
        if (!catalogue.containsKey(route)) {
            error("Unknown route '${route}': choose from ${catalogue.keySet().join(', ')}")
        }
        def used = catalogue[route].collectMany { s -> stepKeys[s] }.toList()
        def unused = entry.keySet().findAll { k -> !(k in ['route', 'name', 'datasets']) && !(k in used) }.toList()
        if (unused) {
            error("Route ${route} does not read ${unused.join(', ')}")
        }
        def expanded = expandEntry(entry)
        def base = entry['name'] ? entry['name'].toString() : route.tokenize(':')[1]
        def routeDefaults = defaults.subMap(used)
        expanded.withIndex().collect { pair ->
            def point = (pair[0] as Map).subMap(used)
            def index = pair[1] as Integer
            def name = expanded.size() > 1 ? "${base}-${pad2(index + 1)}" : base
            [route: route, run: name, datasets: entry['datasets'] ?: [], values: routeDefaults + stringValues(point)]
        }
    }.toList()
    def names = points.collect { p -> "${p['route'].toString().tokenize(':')[0]}:${p['run']}" }.toList()
    def repeated = names.findAll { n -> names.findAll { m -> m == n }.size() > 1 }.toUnique().toList()
    if (repeated) {
        error("Two runs share the name ${repeated.join(', ')}: give each runs-sheet entry its own `name`")
    }
    // Resolve every step's engine, then name the tasks: one name per distinct signature of a step
    def specs = points.collect { p ->
        def steps = catalogue[p['route'].toString()]
        def values = p['values'] as Map<String, String>
        steps.each { s ->
            def key = "${s}_engine"
            if (key in stepKeys[s]) {
                values = values + [(key): resolveEngine(s, values[key] ?: engine)]
            }
        }
        [route: p['route'], run: p['run'], datasets: p['datasets'], steps: steps,
         modality: p['route'].toString().tokenize(':')[0], params: values]
    }.toList()
    def signatures = [:]
    specs.each { spec ->
        def steps = spec['steps'] as List<String>
        steps.withIndex().each { pair ->
            def step = pair[0] as String
            def upto = steps.take((pair[1] as Integer) + 1)
            def signature = signatureOf(upto, spec['params'] as Map<String, String>, stepKeys)
            def known = (signatures[step] ?: []) as List
            if (!(signature in known)) {
                signatures = signatures + [(step): known + [signature]]
            }
        }
    }
    return specs.collect { spec ->
        def steps = spec['steps'] as List<String>
        def tasks = [:]
        steps.withIndex().each { pair ->
            def step = pair[0] as String
            def upto = steps.take((pair[1] as Integer) + 1)
            def known = signatures[step] as List
            def index = known.indexOf(signatureOf(upto, spec['params'] as Map<String, String>, stepKeys))
            def name = known.size() > 1 ? "${step}-${pad2(index + 1)}" : step
            tasks = tasks + [(step): name]
        }
        spec + [tasks: tasks]
    }.toList()
}

def signatureOf(steps: List<String>, values: Map<String, String>, stepKeys: Map<String, List<String>>) -> String {
    return steps.collect { s ->
        s + '(' + stepKeys[s].collect { k -> "${k}=${values[k] ?: ''}" }.join(',') + ')'
    }.join('>')
}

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
        "--counts-key '${values['rna_counts_key']}'",
        values['normalize_target_sum'] ? "--target-sum ${values['normalize_target_sum']}" : '',
        "--flavor ${values['hvg_flavor']}",
        "--n-top-genes ${values['hvg_n_top_genes']}",
        values['hvg_batch_key'] ? "--batch-key '${values['hvg_batch_key']}'" : '',
    ].findAll { a -> a }.join(' ')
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
