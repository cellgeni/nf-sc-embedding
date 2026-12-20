nextflow.enable.types = true

include { samplesheetToList } from 'plugin/nf-schema'
include { RunSpec } from './types'

/*
 * The route catalogue, the run specs built from it, and each step's arguments (docs/developers/architecture.md,
 * "Routes and runs").
 *
 * A route names an embedding. Each of its runs chains steps around it: a feature selection and a normalisation,
 * which the runs sheet's normalize, select and select_on choose and place, a residual regression and a scaling
 * before a gex embedding (regress, scale), then the embedding, then a batch integration of it (integrate). A multiome
 * route embeds both modalities of a shared-cell folder in one step, from a gex run and an atac run of that folder
 * (gex_run, atac_run), which chain their own steps. A run spec is one route with one chain and one resolved set of
 * parameters, before it meets a dataset. Each step reads the parameters listed in stepParams(); a step's task name is
 * shared by every spec that resolves those parameters, and those of the steps before it, to the same values, so shared
 * steps run once. All parameter values are kept as strings: they only ever reach a command line.
 */

// The embedding step of each route, the last step of its runs
def routeEmbedding() -> Map<String, String> {
    return [
        'gex:pca': 'pca',
        'gex:scvi': 'scvi',
        'gex:scanvi': 'scanvi',
        'gex:bivi': 'bivi',
        'gex:resolvi': 'resolvi',
        'gex:scviva': 'scviva',
        'gex:banksy': 'banksy',
        'atac:lsi': 'lsi',
        'atac:spectral': 'spectral',
        'atac:peakvi': 'peakvi',
        'multiome:wnn': 'wnn',
        'multiome:mofa': 'mofa',
        'multiome:spectral': 'multispectral',
        'multiome:multivi': 'multivi',
    ]
}

// The steps a route's embedding builds on, between the steps before it and the embedding: scANVI continues a
// trained scVI model, and scVIVA reads the scVI embedding of each cell's neighbours
def routeModels() -> Map<String, List<String>> {
    return ['gex:scanvi': ['scvi'], 'gex:scviva': ['scvi']]
}

// The steps that read the counts, in the features of the step before them (or its mask): the generative models (biVI
// each gene's spliced and unspliced counts). A normalisation before one of them only serves a selection on its values
// (checkPoints).
def countSteps() -> List<String> {
    return ['scvi', 'scanvi', 'bivi', 'peakvi', 'resolvi', 'scviva']
}

// The steps that read the cells' coordinates (obsm[spatial_key] of the counts object): a dataset without them is
// refused by every run that has one (main.nf, before the runs start)
def spatialSteps() -> List<String> {
    return ['resolvi', 'scviva', 'banksy']
}

// The steps that read each gene's spliced and unspliced counts (the elements spliced_key and unspliced_key name in the
// counts object, such as STARsolo's Velocyto layers): a dataset without them is refused by every run that has one
// (main.nf, before the runs start)
def splicingSteps() -> List<String> {
    return ['bivi']
}

// The steps a run of each modality can put around its embedding: the runs sheet's normalize:, select: and integrate:
// take one of these, or none. regress: (gex only) takes the obs columns to regress out, or none, and scale: (gex only)
// zscore, robust or none. A multiome run has none: its gex and atac runs chain theirs.
def modalitySteps() -> Map<String, Map<String, List<String>>> {
    return [
        gex: [normalize: ['log1pnorm', 'pearson_residuals', 'pflog'], select: ['hvg'], integrate: ['harmony']],
        atac: [normalize: ['tfidf'], select: ['accessible'], integrate: ['harmony']],
    ]
}

// The normalisations whose every value is stored (no zeros stay zero): they write only the genes of a selection
// before them, on the counts, so a selection on their values (select_on normalized), which would need every gene's
// values, is refused, and select_on defaults to counts
def denseSteps() -> List<String> {
    return ['pearson_residuals', 'pflog']
}

// The runs-sheet keys that choose and place a run's steps (chainPoints), rather than set a step's parameter
def chainKeys() -> List<String> {
    return ['normalize', 'select', 'select_on', 'regress', 'scale', 'integrate']
}

// Each route's normalize, select, select_on, regress and scale (gex:pca) and integrate when the runs sheet leaves them
// out.
// Without a normalize step, or with a dense one (denseSteps), select_on defaults to counts, its only order. scVI,
// scANVI and biVI select the PCA's genes by default (the HVG of the log-normalised values, shared with gex:pca runs of
// the same parameters) and read their counts (biVI their spliced and unspliced counts); PeakVI selects on the counts
// and reads them. The spatial routes read every gene
// of a spatial panel by default: ResolVI and scVIVA their counts, BANKSY their log-normalised values.
def routeDefaults() -> Map<String, Map<String, String>> {
    return [
        'gex:pca': [normalize: 'log1pnorm', select: 'hvg', select_on: 'normalized', regress: 'none', scale: 'none',
                    integrate: 'none'],
        'gex:scvi': [normalize: 'log1pnorm', select: 'hvg', select_on: 'normalized', integrate: 'none'],
        'gex:scanvi': [normalize: 'log1pnorm', select: 'hvg', select_on: 'normalized', integrate: 'none'],
        'gex:bivi': [normalize: 'log1pnorm', select: 'hvg', select_on: 'normalized', integrate: 'none'],
        'gex:resolvi': [normalize: 'none', select: 'none', select_on: 'counts', integrate: 'none'],
        'gex:scviva': [normalize: 'none', select: 'none', select_on: 'counts', integrate: 'none'],
        'gex:banksy': [normalize: 'log1pnorm', select: 'none', select_on: 'normalized', integrate: 'none'],
        'atac:lsi': [normalize: 'tfidf', select: 'accessible', select_on: 'counts', integrate: 'none'],
        'atac:spectral': [normalize: 'tfidf', select: 'accessible', select_on: 'counts', integrate: 'none'],
        'atac:peakvi': [normalize: 'none', select: 'accessible', select_on: 'counts', integrate: 'none'],
        'multiome:wnn': [:],
        'multiome:mofa': [:],
        'multiome:spectral': [:],
        'multiome:multivi': [:],
    ]
}

// Parameters each step reads. Engine params are resolved to cpu or gpu, so a CPU and a GPU run never share a task.
// An embedding reads its modality's counts key too: it reads the counts object when no step before it normalises.
def stepParams() -> Map<String, List<String>> {
    return [
        log1pnorm: ['gex_counts_key', 'log1pnorm_target_sum'],
        pearson_residuals: ['gex_counts_key', 'pearson_residuals_theta', 'pearson_residuals_clip'],
        pflog: ['gex_counts_key', 'pflog_alpha'],
        hvg: ['gex_counts_key', 'hvg_flavor', 'hvg_n_top_genes', 'hvg_batch_key'],
        pca: ['gex_counts_key', 'pca_n_comps', 'seed', 'pca_engine'],
        tfidf: ['atac_counts_key', 'tfidf_scale_factor'],
        accessible: ['atac_counts_key', 'accessible_n_features', 'accessible_filter_lower_quantile',
                     'accessible_filter_upper_quantile'],
        lsi: ['atac_counts_key', 'lsi_n_comps', 'lsi_drop_first', 'seed', 'lsi_engine'],
        spectral: ['atac_counts_key', 'spectral_n_comps', 'spectral_weighted_by_sd', 'seed', 'spectral_engine'],
        regress: ['gex_counts_key', 'regress', 'regress_engine'],
        scale: ['gex_counts_key', 'scale', 'scale_by', 'scale_max_value'],
        harmony: ['harmony_batch_key', 'harmony_theta', 'harmony_max_iter', 'seed', 'harmony_engine'],
        // A multiome step reads its two runs' embeddings (wnn) or matrices (mofa, multispectral), which its gex_run and
        // atac_run name; WNN's neighbours per cell are the kNN graph's, --neighbors_n_neighbors
        wnn: ['gex_run', 'atac_run', 'wnn_n_comps', 'seed'],
        mofa: ['gex_run', 'atac_run', 'mofa_n_factors', 'seed'],
        multispectral: ['gex_run', 'atac_run', 'gex_counts_key', 'atac_counts_key', 'multispectral_n_comps',
                        'multispectral_weighted_by_sd', 'seed'],
        // The generative models (scvi-tools) read the counts; scANVI continues its run's scVI model
        scvi: ['gex_counts_key', 'scvi_batch_key', 'scvi_categorical_covariate_keys', 'scvi_continuous_covariate_keys',
               'scvi_n_latent', 'scvi_n_hidden', 'scvi_n_layers', 'scvi_dropout_rate', 'scvi_gene_likelihood',
               'scvi_max_epochs', 'scvi_batch_size', 'scvi_lr', 'seed', 'scvi_engine'],
        scanvi: ['scanvi_label_key', 'scanvi_max_epochs', 'seed', 'scanvi_engine'],
        // biVI reads each gene's unspliced and spliced counts (elements of the counts object, several summed), not
        // gex_counts_key
        bivi: ['spliced_key', 'unspliced_key', 'bivi_mode', 'bivi_batch_key', 'bivi_n_latent', 'bivi_n_hidden',
               'bivi_n_layers', 'bivi_dropout_rate', 'bivi_max_epochs', 'bivi_batch_size', 'bivi_lr', 'seed',
               'bivi_engine'],
        peakvi: ['atac_counts_key', 'peakvi_batch_key', 'peakvi_n_hidden', 'peakvi_n_latent', 'peakvi_max_epochs', 'seed',
                 'peakvi_engine'],
        multivi: ['gex_run', 'atac_run', 'gex_counts_key', 'atac_counts_key', 'multivi_batch_key', 'multivi_n_hidden',
                  'multivi_n_latent', 'multivi_max_epochs', 'seed', 'multivi_engine'],
        // The spatial steps read the cells' coordinates and slices too; scVIVA continues its run's scVI step, whose
        // embedding of each cell's neighbours it reads
        resolvi: ['gex_counts_key', 'spatial_key', 'slice_key', 'resolvi_batch_key', 'resolvi_n_neighbors',
                  'resolvi_n_latent', 'resolvi_n_hidden', 'resolvi_n_layers', 'resolvi_dropout_rate',
                  'resolvi_dispersion', 'resolvi_gene_likelihood', 'resolvi_max_epochs', 'resolvi_batch_size',
                  'resolvi_lr', 'seed', 'resolvi_engine'],
        scviva: ['spatial_key', 'slice_key', 'scviva_label_key', 'scviva_batch_key', 'scviva_k_nn', 'scviva_n_latent',
                 'scviva_n_hidden', 'scviva_n_layers', 'scviva_gene_likelihood', 'scviva_max_epochs', 'seed',
                 'scviva_engine'],
        banksy: ['gex_counts_key', 'spatial_key', 'slice_key', 'banksy_lambda', 'banksy_k_geom', 'banksy_max_m',
                 'banksy_n_comps', 'seed'],
    ]
}

// The runs-sheet keys of a multiome entry that name its input runs, required: a gex run and an atac run of the same
// shared-cell folder
def jointInputs() -> List<String> {
    return ['gex_run', 'atac_run']
}

// Steps whose `auto` engine is the GPU: the ones whose gain is large and grows with the data
def autoGpuSteps() -> List<String> {
    return ['lsi', 'spectral', 'scvi', 'scanvi', 'bivi', 'peakvi', 'multivi', 'resolvi', 'scviva', 'neighbors', 'umap',
            'tsne', 'scib']
}

// Steps with a GPU path at all
def gpuSteps() -> List<String> {
    return ['pca', 'lsi', 'spectral', 'regress', 'harmony', 'scvi', 'scanvi', 'bivi', 'peakvi', 'multivi', 'resolvi',
            'scviva', 'neighbors', 'umap', 'tsne', 'scib']
}

// A run's steps, in order: a selection on the counts, the normalisation, a selection on the normalised values, the
// residual regression and the scaling (gex), the models the route's embedding builds on (routeModels), the embedding,
// then its integration. `none` leaves a step out, and select_on places the selection.
//   'gex:pca', [normalize: log1pnorm, select: hvg, select_on: normalized]         ->  [log1pnorm, hvg, pca]
//   'gex:pca', [normalize: log1pnorm, select: hvg, select_on: counts]             ->  [hvg, log1pnorm, pca]
//   'atac:spectral', [normalize: none, select: accessible, select_on: counts]     ->  [accessible, spectral]
//   'gex:pca', [normalize: none, select: none]                                    ->  [pca]
//   'gex:pca', [..., regress: total_counts, integrate: harmony]  ->  [log1pnorm, hvg, regress, pca, harmony]
//   'gex:pca', [..., regress: sample, scale: zscore]             ->  [log1pnorm, hvg, regress, scale, pca]
//   'gex:scanvi', [normalize: log1pnorm, select: hvg, select_on: normalized]      ->  [log1pnorm, hvg, scvi, scanvi]
//   'gex:scviva', [normalize: none, select: none]                                 ->  [scvi, scviva]
//   'multiome:wnn', [:]                                           ->  [wnn]
def runSteps(route: String, chain: Map<String, String>) -> List<String> {
    if (route.tokenize(':')[0] == 'multiome') {
        return ["${routeEmbedding()[route]}"]
    }
    def selecting = chain['select'] != 'none'
    def steps = []
    if (selecting && chain['select_on'] == 'counts') {
        steps = steps + [chain['select']]
    }
    if (chain['normalize'] != 'none') {
        steps = steps + [chain['normalize']]
    }
    if (selecting && chain['select_on'] == 'normalized') {
        steps = steps + [chain['select']]
    }
    if ((chain['regress'] ?: 'none') != 'none') {
        steps = steps + ['regress']
    }
    if ((chain['scale'] ?: 'none') != 'none') {
        steps = steps + ['scale']
    }
    steps = steps + (routeModels()[route] ?: []) + [routeEmbedding()[route]]
    if ((chain['integrate'] ?: 'none') != 'none') {
        steps = steps + [chain['integrate']]
    }
    return steps.collect { s -> "${s}" }.toList()
}

// The step before a run's step, whose output it reads, or null for its first step (which reads the counts object)
//   [hvg, log1pnorm, pca], 'pca'  ->  'log1pnorm'
//   [hvg, log1pnorm, pca], 'hvg'  ->  null
def stepBefore(steps: List<String>, step: String) -> String? {
    def i = steps.indexOf(step)
    return i > 0 ? steps[i - 1] : null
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
 *   checkEntry    the route exists, its normalize, select and select_on values fit, and some run of the entry reads
 *                 every parameter it sets
 *   gridPoints    one point per grid combination, named, with its steps and every parameter they read
 *   checkPoints   each point's selection can read what select_on gives it; run names are unique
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
//     -> RunSpec grid-01       gex:pca   tasks [log1pnorm: log1pnorm, hvg: hvg, pca: pca-01]
//        RunSpec grid-02       gex:pca   tasks [log1pnorm: log1pnorm, hvg: hvg, pca: pca-02]
//        RunSpec lsi           atac:lsi  tasks [accessible: accessible, tfidf: tfidf, lsi: lsi]
//        RunSpec pca_baseline  gex:pca   tasks [log1pnorm: log1pnorm, hvg: hvg, pca: pca-02]   50 is the default
//        RunSpec lsi_baseline  atac:lsi  tasks [accessible: accessible, tfidf: tfidf, lsi: lsi]   the same as lsi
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
        def routed = entries.collect { e -> e['route'].toString().tokenize(':')[0] }
            .findAll { m -> m in baselineRuns().keySet() }.toUnique().toList()
        entries = entries + routed.collect { m -> baselineEntry(m) }.toList()
    }
    def points = entries.collectMany { e -> gridPoints(e, defaults) }.toList()
    checkPoints(points)
    return nameTasks(points.collect { p -> withEngines(p, engine) }.toList())
}

// The baselines alone, for a launch that starts from existing embeddings (--embeddings, no runs sheet): with --scib,
// one per modality, with the pipeline's parameters, as runSpecs makes them; main.nf gives each to the datasets scib
// scores of its modality. No run shares their tasks, so they are named after their steps.
//   --scib       -> RunSpec pca_baseline  gex:pca   tasks [log1pnorm: log1pnorm, hvg: hvg, pca: pca]
//                   RunSpec lsi_baseline  atac:lsi  tasks [accessible: accessible, tfidf: tfidf, lsi: lsi]
//   no --scib    -> []
def baselineSpecs(scib: Boolean, engine: String, defaults: Map) -> List<RunSpec> {
    if (!scib) {
        return []
    }
    def points = baselineRuns().keySet().collectMany { m -> gridPoints(baselineEntry(m), defaults) }.toList()
    checkPoints(points)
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

// The route exists, normalize, select and integrate name steps of its modality (or none), select_on is counts or
// normalized, regress (gex:pca) names obs columns joined by commas (or none), scale (gex:pca) is zscore, robust or
// none, integrate is none for a generative model (countSteps: it corrects for batches itself), and some run of the
// entry reads every parameter the entry sets (select_on is read by the runs that select)
//   [route: gex:pca, pca_n_comps: 30]                      ->  ok
//   [route: gex:pca, lsi_n_comps: 30]                      ->  error: Route gex:pca does not read lsi_n_comps
//   [route: gex:pca, normalize: tfidf]                     ->  error: ... normalize takes log1pnorm or none ...
//   [route: gex:pca, normalize: none, log1pnorm_target_sum: 1e4]  ->  error: ... does not read log1pnorm_target_sum
//   [route: atac:lsi, regress: total_counts]               ->  error: ... regress is for gex:pca ...
//   [route: gex:pca, scale: robust, scale_by: sample]      ->  ok
//   [route: gex:pca, scale_by: sample]                     ->  error: ... does not read scale_by (scale is none)
//   [route: gex:scvi, scale: zscore]                       ->  error: ... scale is for gex:pca ...
//   [route: gex:pca, integrate: harmony, harmony_theta: 1] ->  ok
//   [route: gex:scvi, integrate: harmony]                  ->  error: ... scvi corrects for batches itself ...
//   [route: multiome:wnn, gex_run: pca, atac_run: lsi]     ->  ok
//   [route: multiome:wnn, gex_run: pca]                    ->  error: Route multiome:wnn needs atac_run ...
//   [route: multiome:wnn, ..., normalize: none]            ->  error: ... takes no normalize ...
def checkEntry(entry: Map) {
    def route = entry['route'].toString()
    if (!routeEmbedding().containsKey(route)) {
        error("Unknown route '${route}': choose from ${routeEmbedding().keySet().join(', ')}")
    }
    def modality = route.tokenize(':')[0]
    if (modality == 'multiome') {
        def missing = jointInputs().findAll { k -> !valuesOf(entry, k) }.toList()
        if (missing) {
            error("Route ${route} needs ${missing.join(' and ')}: the name of the gex run and of the atac run it " +
                  'embeds together')
        }
        def chained = chainKeys().findAll { k -> valuesOf(entry, k) }.toList()
        if (chained) {
            error("Route ${route} takes no ${chained.join(', ')}: its gex_run and atac_run chain their own steps")
        }
    }
    else if (jointInputs().any { k -> valuesOf(entry, k) }) {
        error("Route ${route} does not read gex_run or atac_run: they name the runs of a multiome route")
    }
    if (modality == 'multiome') {
        def read = stepParams()[routeEmbedding()[route]]
        def unused = entry.keySet().collect { k -> "${k}" }
            .findAll { k -> !(k in ['route', 'name', 'datasets']) && !(k in read) }.toList()
        if (unused) {
            error("Route ${route} does not read ${unused.join(', ')}")
        }
        return
    }
    def allowed = [
        normalize: modalitySteps()[modality]['normalize'] + ['none'],
        select: modalitySteps()[modality]['select'] + ['none'],
        select_on: ['counts', 'normalized'],
        integrate: modalitySteps()[modality]['integrate'] + ['none'],
    ]
    def regresses = valuesOf(entry, 'regress')
    if (regresses && !routeDefaults()[route].containsKey('regress')) {
        error("Route ${route}: regress is for gex:pca (it regresses obs columns out of each gene before the PCA)")
    }
    def badRegress = regresses.findAll { v -> v.contains("'") || v.tokenize(',').any { k -> !k.trim() } }.toList()
    if (badRegress) {
        error("Route ${route}: regress takes obs column names joined by commas, or none, not ${badRegress.join(', ')}")
    }
    def scales = valuesOf(entry, 'scale')
    if (scales && !routeDefaults()[route].containsKey('scale')) {
        error("Route ${route}: scale is for gex:pca (it scales each gene before the PCA)")
    }
    def badScale = scales.findAll { v -> !(v in ['zscore', 'robust', 'none']) }.toList()
    if (badScale) {
        error("Route ${route}: scale takes zscore, robust or none, not ${badScale.join(', ')}")
    }
    def integrates = valuesOf(entry, 'integrate').findAll { v -> v != 'none' }.toList()
    if (integrates && routeEmbedding()[route] in countSteps()) {
        def corrected = routeEmbedding().keySet().findAll { r ->
            !r.startsWith('multiome:') && !(routeEmbedding()[r] in countSteps())
        }.toList()
        error("Route ${route}: integrate ${integrates.join(', ')} is for ${corrected.join(', ')}; " +
              "${routeEmbedding()[route]} corrects for batches itself, in the model (its batch key, default " +
              '--batch_key): leave integrate out')
    }
    allowed.entrySet().each { a ->
        def bad = valuesOf(entry, a.key).findAll { v -> !(v in a.value) }
        if (bad) {
            error("Route ${route}: ${a.key} takes ${a.value.join(' or ')}, not ${bad.join(', ')}")
        }
    }
    def chains = chainPoints(entry)
    def read = chains.collectMany { c -> runSteps(route, c).collectMany { s -> stepParams()[s] } }.toList() +
        ['normalize', 'select', 'regress', 'scale', 'integrate'] +
            (chains.any { c -> c['select'] != 'none' } ? ['select_on'] : [])
    def unused = entry.keySet().collect { k -> "${k}" }.findAll { k -> !(k in ['route', 'name', 'datasets']) && !(k in read) }
        .toList()
    if (unused) {
        def why = unused.contains('select_on') ? ' (select_on places a selection, and its runs select nothing)' : ''
        error("Route ${route} with these steps does not read ${unused.join(', ')}${why}")
    }
}

// An entry's values of one key, as a list of strings (a grid axis gives several, a missing key none)
//   [normalize: [log1pnorm, none]], 'normalize'  ->  [log1pnorm, none]
//   [select: hvg], 'select'                      ->  [hvg]
def valuesOf(entry: Map, key: String) -> List<String> {
    def v = entry[key]
    if (v == null) {
        return []
    }
    if (v instanceof List) {
        return (v as List).collect { x -> "${x}" }.toList()
    }
    return ["${v}"]
}

// Each combination of an entry's normalize, select, select_on, regress and scale (gex) and integrate, the route's
// defaults filling those it leaves out. Without a normalize step, or with a dense one (denseSteps), select_on defaults
// to counts, and select_on normalized is refused; with select none, select_on is left out (nothing is placed).
// regress's columns are trimmed. Duplicates are dropped.
//   [route: gex:pca]                                 ->  [[normalize: log1pnorm, select: hvg, select_on: normalized,
//                                                          regress: none, scale: none, integrate: none]]
//   [route: gex:pca, select_on: counts]              ->  [[..., select_on: counts, regress: none, scale: none, ...]]
//   [route: gex:pca, scale: [zscore, robust]]        ->  [[..., scale: zscore, ...], [..., scale: robust, ...]]
//   [route: gex:pca, normalize: [log1pnorm, none]]   ->  [[normalize: log1pnorm, ..., select_on: normalized, ...],
//                                                         [normalize: none, select: hvg, select_on: counts, ...]]
//   [route: atac:lsi, select: none]                  ->  [[normalize: tfidf, select: none, integrate: none]]
//   [route: atac:lsi, integrate: [none, harmony]]    ->  [[..., integrate: none], [..., integrate: harmony]]
//   [route: gex:pca, normalize: pflog]               ->  [[normalize: pflog, select: hvg, select_on: counts, ...]]
//   [route: gex:pca, normalize: none, select_on: normalized]  ->  error: select_on normalized needs a normalize step
//   [route: gex:pca, normalize: pflog, select_on: normalized] ->  error: ... pflog stores every value ...
def chainPoints(entry: Map) -> List<Map<String, String>> {
    def route = entry['route'].toString()
    if (route.tokenize(':')[0] == 'multiome') {
        return [[:] as Map<String, String>]
    }
    def defaults = routeDefaults()[route]
    def normalizes = valuesOf(entry, 'normalize') ?: ["${defaults['normalize']}"]
    def selects = valuesOf(entry, 'select') ?: ["${defaults['select']}"]
    def ons = valuesOf(entry, 'select_on')
    def regresses = defaults.containsKey('regress')
        ? (valuesOf(entry, 'regress') ?: ["${defaults['regress']}"])
            .collect { v -> v.tokenize(',').collect { k -> k.trim() }.join(',') }.toList()
        : ['']
    def scales = defaults.containsKey('scale') ? (valuesOf(entry, 'scale') ?: ["${defaults['scale']}"]) : ['']
    def integrates = valuesOf(entry, 'integrate') ?: ["${defaults['integrate']}"]
    def chains = normalizes.collectMany { n ->
        selects.collectMany { s ->
            def places = ons ?: [n == 'none' || n in denseSteps() ? 'counts' : "${defaults['select_on']}"]
            places.collectMany { o ->
                if (s != 'none' && o == 'normalized' && n == 'none') {
                    error("Route ${route}: select_on normalized needs a normalize step, and this run has normalize none" +
                          " (without one, the selection reads the counts: leave select_on out, or give the" +
                          " combination its own entry)")
                }
                if (s != 'none' && o == 'normalized' && n in denseSteps()) {
                    error("Route ${route}: normalize ${n} stores every value, so it writes only the genes a selection" +
                          " on the counts keeps, and select_on normalized, which would need all of them, is not" +
                          " possible: leave select_on out (it defaults to counts), or give the combination its own entry")
                }
                def placed = s == 'none' ? [normalize: n, select: s] : [normalize: n, select: s, select_on: o]
                regresses.collectMany { g ->
                    scales.collectMany { c ->
                        integrates.collect { i ->
                            placed + (g ? [regress: g] : [:]) + (c ? [scale: c] : [:]) + [integrate: i]
                        }
                    }
                }
            }
        }
    }.toList()
    def keys = chains.collect { c -> "${c}" }.toList()
    return (0..<chains.size()).findAll { i -> keys.indexOf(keys[i]) == i }
        .collect { i -> chains[i] as Map<String, String> }.toList()
}

// One point per combination of the entry's list values (`datasets` is a filter, not an axis), named by the entry's
// `name`, or else the route's embedding step (with _regress, _scale and _harmony when every run of the entry
// regresses, scales or integrates), plus -01, -02, ... in a grid. normalize, select and select_on are expanded
// first (chainPoints); each of their combinations has its own steps, which give its parameter axes. Its values are
// normalize, select and select_on, then every parameter its steps read: the entry's, else the pipeline's
// (`defaults`: every step parameter's pipeline-wide value, from main.nf), as strings.
//   [route: gex:pca, name: grid, pca_n_comps: [30, 50]]
//     -> [route: gex:pca, run: grid-01, steps: [log1pnorm, hvg, pca], datasets: [],
//         values: [normalize: log1pnorm, select: hvg, select_on: normalized, gex_counts_key: X, ..., pca_n_comps: 30,
//                  ...]]
//        [route: gex:pca, run: grid-02, ..., values: [..., pca_n_comps: 50, ...]]
//   [route: atac:spectral, normalize: none, datasets: [atlas]]
//     -> [route: atac:spectral, run: spectral, steps: [accessible, spectral], datasets: [atlas],
//         values: [normalize: none, select: accessible, select_on: counts, atac_counts_key: X, ...]]
def gridPoints(entry: Map, defaults: Map) -> List<Map> {
    def route = entry['route'].toString()
    def points = chainPoints(entry).collectMany { chain ->
        def steps = runSteps(route, chain)
        def used = steps.collectMany { s -> stepParams()[s] }.toUnique().toList()
        // regress and scale are both chain keys and their steps' parameters: chainPoints has expanded them
        def own = used.findAll { k -> !(k in chainKeys()) }.toList()
        def axes = entry.keySet().findAll { k -> k in own && entry[k] instanceof List }.toList()
        def grid = axes.inject([[:]]) { acc, k ->
            acc.collectMany { m -> (entry[k] as List).collect { v -> m + [(k): v] } }.toList()
        }
        def pipeline = stringValues(defaults).subMap(own)
        grid.collect { g -> [steps: steps, values: chain + pipeline + stringValues(entry.subMap(own) + (g as Map))] }
    }.toList()
    def regressed = points.every { p -> 'regress' in (p['steps'] as List) } ? '_regress' : ''
    def scaled = points.every { p -> 'scale' in (p['steps'] as List) } ? '_scale' : ''
    def integrated = points.every { p -> 'harmony' in (p['steps'] as List) } ? '_harmony' : ''
    def base = entry['name'] ? entry['name'].toString() : routeEmbedding()[route] + regressed + scaled + integrated
    return points.withIndex().collect { pair ->
        def name = points.size() > 1 ? "${base}-${pad2((pair[1] as Integer) + 1)}" : base
        def point = pair[0] as Map
        [route: route, run: name, steps: point['steps'], datasets: entry['datasets'] ?: [], values: point['values']]
    }.toList()
}

// Each point's selection reads what select_on gives it: hvg's seurat and cell_ranger flavours select on
// log-normalised values, so they cannot select on the counts (seurat_v3, seurat_v3_paper and pearson_residuals can). A
// model that reads the counts (countSteps) uses a normalisation only through the selection on its values: one it
// would not read is refused. Run names are unique, across modalities too: the shared-cell folder of a multiome dataset
// holds the runs of both (embeddings/runs/<run>.npy), and runs.csv has a row per name.
//   [run: pca, steps: [hvg, log1pnorm, pca], values: [hvg_flavor: seurat, ...]]
//     ->  error: Run pca: hvg_flavor seurat selects on log-normalised values, but select_on counts ...
//   [run: peakvi, steps: [accessible, tfidf, peakvi], ...]     ->  error: Run peakvi: peakvi reads the counts ...
//   [gex:pca, run: pca], [atac:lsi, run: lsi]                       ->  ok
//   [gex:pca, run: pca], [gex:pca, run: pca] (two unnamed entries)  ->  error: Two runs share the name pca
//   [gex:pca, run: x], [atac:lsi, run: x]                           ->  error: Two runs share the name x
//   [multiome:wnn, values: [gex_run: pca, atac_run: lsi]] with runs pca (gex:pca) and lsi (atac:lsi)  ->  ok
//   [multiome:wnn, values: [gex_run: lsi, ...]]                     ->  error: Run wnn: gex_run lsi is not a gex run
def checkPoints(points: List<Map>) {
    points.each { p ->
        def steps = p['steps'] as List<String>
        def values = p['values'] as Map<String, String>
        if ('hvg' in steps && stepBefore(steps, 'hvg') == null && values['hvg_flavor'] in ['seurat', 'cell_ranger']) {
            def why = values['normalize'] in denseSteps()
                ? " (normalize ${values['normalize']} selects on the counts only)" : ', or select_on normalized'
            error("Run ${p['run']}: hvg_flavor ${values['hvg_flavor']} selects on log-normalised values, but select_on" +
                  " counts selects on the counts: use seurat_v3, seurat_v3_paper or pearson_residuals${why}")
        }
        def model = steps.find { s -> s in countSteps() }
        def normalizes = (values['normalize'] ?: 'none') != 'none'
        def selectsAfter = (values['select'] ?: 'none') != 'none' && values['select_on'] == 'normalized'
        if (model && normalizes && !selectsAfter) {
            if (values['normalize'] in denseSteps()) {
                error("Run ${p['run']}: ${model} reads the counts, so a normalisation serves it only through a" +
                      " selection on its values, which normalize ${values['normalize']} cannot give (it takes" +
                      ' select_on counts only): use normalize none')
            }
            error("Run ${p['run']}: ${model} reads the counts, so normalize ${values['normalize']} would only serve a" +
                  ' selection on its values (select_on normalized): use normalize none, or select on the normalised' +
                  ' values')
        }
    }
    def modalities = points.inject([:]) { acc, p -> acc + [(p['run'].toString()): p['route'].toString().tokenize(':')[0]] }
    points.findAll { p -> p['route'].toString().tokenize(':')[0] == 'multiome' }.each { p ->
        def values = p['values'] as Map<String, String>
        ['gex', 'atac'].each { m ->
            def name = values[m + '_run']
            if (modalities[name] != m || name in baselineRuns().values()) {
                error("Run ${p['run']}: ${m}_run ${name} is not a ${m} run of the runs sheet")
            }
        }
    }
    def names = points.collect { p -> "${p['run']}" }.toList()
    def repeated = names.findAll { n -> names.findAll { m -> m == n }.size() > 1 }.toUnique().toList()
    if (repeated) {
        error("Two runs share the name ${repeated.join(', ')}: give each runs-sheet entry its own `name` (names are " +
              'unique across modalities too)')
    }
}

// Each step's engine, resolved to cpu or gpu: the run's <step>_engine, else --engine (resolveEngine). Engines are
// parameters like any other, so a CPU run and a GPU run never share a task.
//   [steps: [accessible, tfidf, lsi], values: [..., lsi_engine: auto]], --engine cpu  ->  values [..., lsi_engine: gpu]
//   [steps: [accessible, tfidf, lsi], values: [...]],                    --engine cpu  ->  values [..., lsi_engine: cpu]
def withEngines(point: Map, engine: String) -> Map {
    def values = point['values'] as Map<String, String>
    (point['steps'] as List<String>).each { s ->
        def key = "${s}_engine"
        if (key in stepParams()[s]) {
            values = values + [(key): resolveEngine(s, values[key] ?: engine)]
        }
    }
    return point + [values: values]
}

// The task of each step of each run. A step's signature is its parameters and those of the steps before it, in
// order; runs with the same signature share the task. A step with one signature among all runs is named after the
// step, one with several <step>-01, -02, ... in order of first appearance.
//   grid-01 [hvg_n_top_genes: 2000, pca_n_comps: 30]  ->  tasks [log1pnorm: log1pnorm, hvg: hvg-01, pca: pca-01]
//   grid-02 [hvg_n_top_genes: 2000, pca_n_comps: 50]  ->  tasks [log1pnorm: log1pnorm, hvg: hvg-01, pca: pca-02]
//   grid-03 [hvg_n_top_genes: 5000, pca_n_comps: 30]  ->  tasks [log1pnorm: log1pnorm, hvg: hvg-02, pca: pca-03]
def nameTasks(points: List<Map>) -> List<RunSpec> {
    def signatures = points.collect { p ->
        stepSignatures(p['steps'] as List<String>, p['values'] as Map<String, String>)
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
               datasets: p['datasets'] as List<String>, steps: p['steps'] as List<String>,
               params: p['values'] as Map<String, String>, tasks: tasks as Map<String, String>)
    }.toList()
}

// The signature of each step of a run: the step's parameters and those of the steps before it, in order, so two
// runs that place the selection differently never share a task
//   [log1pnorm, hvg, pca], [hvg_n_top_genes: 5000, pca_n_comps: 30, ...]
//     -> [log1pnorm: 'log1pnorm(gex_counts_key=X,log1pnorm_target_sum=10000.0)',
//         hvg: 'log1pnorm(...)>hvg(gex_counts_key=X,...,hvg_n_top_genes=5000,...)',
//         pca: 'log1pnorm(...)>hvg(...)>pca(gex_counts_key=X,pca_n_comps=30,...)']
def stepSignatures(steps: List<String>, values: Map<String, String>) -> Map<String, String> {
    def signature = ''
    def signatures = [:]
    steps.each { s ->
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
//   resolveEngine('hvg', 'gpu')             -> 'cpu'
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
def log1pnormArgs(values: Map<String, String>) -> String {
    return [
        "--counts-key '${values['gex_counts_key']}'",
        values['log1pnorm_target_sum'] ? "--target-sum ${values['log1pnorm_target_sum']}" : '',
    ].findAll { a -> a }.join(' ')
}

// Each run of a dense normalisation sets its own clip or alpha, or leaves them to the script: clip sqrt(number of
// cells), alpha estimated from the counts
def pearsonResidualsArgs(values: Map<String, String>) -> String {
    return [
        "--counts-key '${values['gex_counts_key']}'",
        "--theta ${values['pearson_residuals_theta']}",
        values['pearson_residuals_clip'] ? "--clip ${values['pearson_residuals_clip']}" : '',
    ].findAll { a -> a }.join(' ')
}

def pflogArgs(values: Map<String, String>) -> String {
    return [
        "--counts-key '${values['gex_counts_key']}'",
        values['pflog_alpha'] ? "--alpha ${values['pflog_alpha']}" : '',
    ].findAll { a -> a }.join(' ')
}

// Before or after the normalisation alike: HVG reads the counts, and SCANPY_HVG_AFTER also gets the normalised object
def hvgArgs(values: Map<String, String>) -> String {
    return [
        "--counts-key '${values['gex_counts_key']}'",
        "--flavor ${values['hvg_flavor']}",
        "--n-top-genes ${values['hvg_n_top_genes']}",
        values['hvg_batch_key'] ? "--batch-key '${values['hvg_batch_key']}'" : '',
    ].findAll { a -> a }.join(' ')
}

def tfidfArgs(values: Map<String, String>) -> String {
    return "--counts-key '${values['atac_counts_key']}' --scale-factor ${values['tfidf_scale_factor']}"
}

// On the counts, a feature mask; on the normalised values (select_on normalized), the selected features of TF-IDF's
// output, whose matrix is X
def accessibleArgs(values: Map<String, String>) -> String {
    return [
        values['select_on'] == 'normalized' ? '--counts-key X --subset' : "--counts-key '${values['atac_counts_key']}'",
        "--n-features ${values['accessible_n_features']}",
        "--filter-lower-quantile ${values['accessible_filter_lower_quantile']}",
        "--filter-upper-quantile ${values['accessible_filter_upper_quantile']}",
    ].join(' ')
}

// The matrix an embedding reads: X of the normalised object when the run normalises, or of the regressed or scaled one
// when it regresses or scales, else the counts
//   [normalize: log1pnorm, gex_counts_key: layers/counts], 'gex_counts_key'                 ->  'X'
//   [normalize: none, gex_counts_key: layers/counts], 'gex_counts_key'                      ->  'layers/counts'
//   [normalize: none, regress: total_counts, gex_counts_key: layers/counts], 'gex_counts_key'  ->  'X'
//   [normalize: none, scale: zscore, gex_counts_key: layers/counts], 'gex_counts_key'       ->  'X'
def matrixKey(values: Map<String, String>, countsKey: String) -> String {
    def transformed = values['normalize'] != 'none' || (values['regress'] ?: 'none') != 'none' ||
        (values['scale'] ?: 'none') != 'none'
    return transformed ? 'X' : "${values[countsKey]}"
}

// The regression reads X of the normalised object when the run normalises, else the counts; it reads the counts
// (--counts-key) too when it computes total_counts or n_genes_by_counts, which the counts object may not hold
def regressArgs(values: Map<String, String>) -> String {
    return [
        "--matrix-key '${values['normalize'] == 'none' ? values['gex_counts_key'] : 'X'}'",
        "--counts-key '${values['gex_counts_key']}'",
        "--keys '${values['regress']}'",
    ].join(' ')
}

// The scaling reads X of the step before it when the run normalises or regresses, else the counts; scale_by, when set,
// scales each of its groups on its own
//   [scale: robust, scale_by: sample, scale_max_value: 10.0, normalize: log1pnorm, ...]
//     ->  "--matrix-key 'X' --method robust --by 'sample' --max-value 10.0"
def scaleArgs(values: Map<String, String>) -> String {
    def counts = values['normalize'] == 'none' && (values['regress'] ?: 'none') == 'none'
    return [
        "--matrix-key '${counts ? values['gex_counts_key'] : 'X'}'",
        "--method ${values['scale']}",
        values['scale_by'] ? "--by '${values['scale_by']}'" : '',
        "--max-value ${values['scale_max_value']}",
    ].findAll { a -> a }.join(' ')
}

def harmonyArgs(values: Map<String, String>) -> String {
    return [
        "--batch-key '${values['harmony_batch_key']}'",
        "--theta ${values['harmony_theta']}",
        "--max-iter ${values['harmony_max_iter']}",
        "--seed ${values['seed']}",
    ].join(' ')
}

// The kNN graph, the UMAP and the t-SNE take the pipeline's parameters, the same for every run (as main.nf passes
// them)
def neighborsArgs(values: Map<String, String>) -> String {
    return "--n-neighbors ${values['neighbors_n_neighbors']}"
}

def umapArgs(values: Map<String, String>) -> String {
    return "--min-dist ${values['umap_min_dist']} --seed ${values['seed']}"
}

def tsneArgs(values: Map<String, String>) -> String {
    return "--perplexity ${values['tsne_perplexity']} --seed ${values['seed']}"
}

// The low-dimensional visualisations --lowdim asks for, in its order: umap, tsne, or none of them
//   'umap,tsne'  ->  [umap, tsne]
//   'tsne'       ->  [tsne]
//   'none'       ->  []
//   'umap,pca'   ->  error: --lowdim takes umap and tsne, separated by commas, or none
def lowdimMethods(text: String) -> List<String> {
    def methods = text.tokenize(',').collect { m -> m.trim() }.toList()
    if (methods == ['none']) {
        return []
    }
    if (!methods || methods.any { m -> !(m in ['umap', 'tsne']) } || methods.toUnique().size() != methods.size()) {
        error("--lowdim '${text}': give umap and tsne, separated by commas, or none")
    }
    return methods
}

def pcaArgs(values: Map<String, String>) -> String {
    return [
        "--matrix-key '${matrixKey(values, 'gex_counts_key')}'",
        "--n-comps ${values['pca_n_comps']}",
        "--seed ${values['seed']}",
    ].findAll { a -> a }.join(' ')
}

def lsiArgs(values: Map<String, String>) -> String {
    return [
        "--matrix-key '${matrixKey(values, 'atac_counts_key')}'",
        "--n-comps ${values['lsi_n_comps']}",
        values['lsi_drop_first'] == 'true' ? '--drop-first' : '',
        "--seed ${values['seed']}",
    ].findAll { a -> a }.join(' ')
}

// WNN's neighbours per cell are the kNN graph's (main.nf's neighbors_params), so its graph stands in for the run's
def wnnArgs(values: Map<String, String>, neighbors: Map<String, String>) -> String {
    return "--n-neighbors ${neighbors['neighbors_n_neighbors']} --n-comps ${values['wnn_n_comps']} --seed ${values['seed']}"
}

// MOFA+ reads the matrix each run's embedding read: X of its normalised (or regressed) object, else its counts
//   [mofa_n_factors: 10, seed: 4], [normalize: log1pnorm, ...], [normalize: tfidf, ...]
//     ->  "--gex-key 'X' --atac-key 'X' --n-factors 10 --seed 4"
def mofaArgs(values: Map<String, String>, gex: Map<String, String>, atac: Map<String, String>) -> String {
    return [
        "--gex-key '${matrixKey(gex, 'gex_counts_key')}'",
        "--atac-key '${matrixKey(atac, 'atac_counts_key')}'",
        "--n-factors ${values['mofa_n_factors']}",
        "--seed ${values['seed']}",
    ].join(' ')
}

// The joint spectral reads each modality's counts (snapATAC2 weights the features itself)
def multispectralArgs(values: Map<String, String>) -> String {
    return [
        "--gex-key '${values['gex_counts_key']}'",
        "--atac-key '${values['atac_counts_key']}'",
        "--n-comps ${values['multispectral_n_comps']}",
        values['multispectral_weighted_by_sd'] == 'false' ? '--no-weighted-by-sd' : '',
        "--seed ${values['seed']}",
    ].findAll { a -> a }.join(' ')
}

// scVI reads the counts in its run's genes; covariate keys and max_epochs only when the run sets them
def scviArgs(values: Map<String, String>) -> String {
    return [
        "--counts-key '${values['gex_counts_key']}'",
        "--batch-key '${values['scvi_batch_key']}'",
        values['scvi_categorical_covariate_keys']
            ? "--categorical-covariate-keys '${values['scvi_categorical_covariate_keys']}'" : '',
        values['scvi_continuous_covariate_keys']
            ? "--continuous-covariate-keys '${values['scvi_continuous_covariate_keys']}'" : '',
        "--n-latent ${values['scvi_n_latent']}",
        "--n-hidden ${values['scvi_n_hidden']}",
        "--n-layers ${values['scvi_n_layers']}",
        "--dropout-rate ${values['scvi_dropout_rate']}",
        "--gene-likelihood ${values['scvi_gene_likelihood']}",
        values['scvi_max_epochs'] ? "--max-epochs ${values['scvi_max_epochs']}" : '',
        "--batch-size ${values['scvi_batch_size']}",
        "--lr ${values['scvi_lr']}",
        "--seed ${values['seed']}",
    ].findAll { a -> a }.join(' ')
}

// scANVI reads the same counts as its run's scVI model
def scanviArgs(values: Map<String, String>) -> String {
    return [
        "--counts-key '${values['gex_counts_key']}'",
        "--label-key '${values['scanvi_label_key']}'",
        values['scanvi_max_epochs'] ? "--max-epochs ${values['scanvi_max_epochs']}" : '',
        "--seed ${values['seed']}",
    ].findAll { a -> a }.join(' ')
}

// biVI reads each gene's unspliced and spliced counts in its run's genes (elements of the counts object, several
// summed); max_epochs only when the run sets it
//   [spliced_key: layers/spliced, unspliced_key: layers/unspliced,layers/ambiguous, bivi_mode: bursty, ...]
//     ->  "--spliced-key 'layers/spliced' --unspliced-key 'layers/unspliced,layers/ambiguous' --mode bursty ..."
def biviArgs(values: Map<String, String>) -> String {
    return [
        "--spliced-key '${values['spliced_key']}'",
        "--unspliced-key '${values['unspliced_key']}'",
        "--mode ${values['bivi_mode']}",
        "--batch-key '${values['bivi_batch_key']}'",
        "--n-latent ${values['bivi_n_latent']}",
        "--n-hidden ${values['bivi_n_hidden']}",
        "--n-layers ${values['bivi_n_layers']}",
        "--dropout-rate ${values['bivi_dropout_rate']}",
        values['bivi_max_epochs'] ? "--max-epochs ${values['bivi_max_epochs']}" : '',
        "--batch-size ${values['bivi_batch_size']}",
        "--lr ${values['bivi_lr']}",
        "--seed ${values['seed']}",
    ].findAll { a -> a }.join(' ')
}

def peakviArgs(values: Map<String, String>) -> String {
    return [
        "--counts-key '${values['atac_counts_key']}'",
        "--batch-key '${values['peakvi_batch_key']}'",
        values['peakvi_n_hidden'] ? "--n-hidden ${values['peakvi_n_hidden']}" : '',
        values['peakvi_n_latent'] ? "--n-latent ${values['peakvi_n_latent']}" : '',
        "--max-epochs ${values['peakvi_max_epochs']}",
        "--seed ${values['seed']}",
    ].findAll { a -> a }.join(' ')
}

// MultiVI reads each modality's counts, in the features of the matrix its run's embedding read (or its mask)
def multiviArgs(values: Map<String, String>) -> String {
    return [
        "--gex-key '${values['gex_counts_key']}'",
        "--atac-key '${values['atac_counts_key']}'",
        "--batch-key '${values['multivi_batch_key']}'",
        values['multivi_n_hidden'] ? "--n-hidden ${values['multivi_n_hidden']}" : '',
        values['multivi_n_latent'] ? "--n-latent ${values['multivi_n_latent']}" : '',
        "--max-epochs ${values['multivi_max_epochs']}",
        "--seed ${values['seed']}",
    ].findAll { a -> a }.join(' ')
}

// ResolVI reads the counts in its run's genes, and the coordinates and slices of the counts object
def resolviArgs(values: Map<String, String>) -> String {
    return [
        "--counts-key '${values['gex_counts_key']}'",
        "--spatial-key '${values['spatial_key']}'",
        "--slice-key '${values['slice_key']}'",
        "--batch-key '${values['resolvi_batch_key']}'",
        "--n-neighbors ${values['resolvi_n_neighbors']}",
        "--n-latent ${values['resolvi_n_latent']}",
        "--n-hidden ${values['resolvi_n_hidden']}",
        "--n-layers ${values['resolvi_n_layers']}",
        "--dropout-rate ${values['resolvi_dropout_rate']}",
        "--dispersion ${values['resolvi_dispersion']}",
        "--gene-likelihood ${values['resolvi_gene_likelihood']}",
        "--max-epochs ${values['resolvi_max_epochs']}",
        "--batch-size ${values['resolvi_batch_size']}",
        "--lr ${values['resolvi_lr']}",
        "--seed ${values['seed']}",
    ].findAll { a -> a }.join(' ')
}

// scVIVA reads the same counts as its run's scVI model, and that model's embedding of each cell's niche
def scvivaArgs(values: Map<String, String>) -> String {
    return [
        "--counts-key '${values['gex_counts_key']}'",
        "--label-key '${values['scviva_label_key']}'",
        "--spatial-key '${values['spatial_key']}'",
        "--slice-key '${values['slice_key']}'",
        "--batch-key '${values['scviva_batch_key']}'",
        "--k-nn ${values['scviva_k_nn']}",
        "--n-latent ${values['scviva_n_latent']}",
        "--n-hidden ${values['scviva_n_hidden']}",
        "--n-layers ${values['scviva_n_layers']}",
        "--gene-likelihood ${values['scviva_gene_likelihood']}",
        values['scviva_max_epochs'] ? "--max-epochs ${values['scviva_max_epochs']}" : '',
        "--seed ${values['seed']}",
    ].findAll { a -> a }.join(' ')
}

// BANKSY reads the matrix of the step before it (the counts when its run normalises nothing), and the coordinates and
// slices of the counts object
def banksyArgs(values: Map<String, String>) -> String {
    return [
        "--matrix-key '${matrixKey(values, 'gex_counts_key')}'",
        "--spatial-key '${values['spatial_key']}'",
        "--slice-key '${values['slice_key']}'",
        "--lambda ${values['banksy_lambda']}",
        "--k-geom ${values['banksy_k_geom']}",
        "--max-m ${values['banksy_max_m']}",
        "--n-comps ${values['banksy_n_comps']}",
        "--seed ${values['seed']}",
    ].findAll { a -> a }.join(' ')
}

def spectralArgs(values: Map<String, String>) -> String {
    return [
        "--matrix-key '${matrixKey(values, 'atac_counts_key')}'",
        "--n-comps ${values['spectral_n_comps']}",
        values['spectral_weighted_by_sd'] == 'false' ? '--no-weighted-by-sd' : '',
        "--seed ${values['seed']}",
    ].findAll { a -> a }.join(' ')
}
