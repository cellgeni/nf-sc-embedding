nextflow.enable.types = true

include { SNAPATAC2_SELECTFEATURES as SNAPATAC2_SELECTFEATURES_BEFORE } from '../../../modules/cellgeni/snapatac2/selectfeatures'
include { ATAC_TFIDF } from '../../../modules/cellgeni/atac/tfidf'
include { SNAPATAC2_SELECTFEATURES as SNAPATAC2_SELECTFEATURES_AFTER } from '../../../modules/cellgeni/snapatac2/selectfeatures'
include { ATAC_LSI } from '../../../modules/cellgeni/atac/lsi'
include { CUPY_LSI } from '../../../modules/cellgeni/cupy/lsi'
include { SNAPATAC2_SPECTRAL } from '../../../modules/cellgeni/snapatac2/spectral'
include { CUPY_SPECTRAL } from '../../../modules/cellgeni/cupy/spectral'
include { Run; Embedding } from '../../../workflows/types'
include { accessibleArgs; lsiArgs; routeEmbedding; spectralArgs; stepBefore; tfidfArgs } from '../../../workflows/routes'

/*
 * EMBED_ATAC: the ATAC routes, from runs to embeddings. A run's steps (workflows/routes.nf, runSteps) are
 *   atac:lsi       [accessible on the counts] [tfidf] [accessible on TF-IDF] lsi
 *   atac:spectral  [accessible on the counts] [tfidf] [accessible on TF-IDF] spectral
 * where normalize: and select: leave steps out and select_on places the selection; the default is
 * accessible > tfidf > lsi (or spectral).
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/developers/flow.md
 *
 *   STEP 1   SNAPATAC2_SELECTFEATURES_BEFORE  once per selection task on the counts: a feature mask (var['selected'],
 *                                             no cells)
 *   STEP 2   ATAC_TFIDF                       once per TF-IDF task: TF-IDF of every peak, or of its selection task's
 *                                             peaks, with cell totals over every peak
 *   STEP 3   SNAPATAC2_SELECTFEATURES_AFTER   once per selection task on TF-IDF (select_on normalized): the selected
 *                                             peaks of its TF-IDF task's object (--subset)
 *   STEP 4   ATAC_LSI                         once per LSI task, on what the step before it wrote, or on the counts:
 *                                             a slim object with X_lsi; CUPY_LSI for the tasks whose engine is gpu
 *   STEP 5   SNAPATAC2_SPECTRAL               once per spectral task, likewise: a slim object with X_spectral;
 *                                             CUPY_SPECTRAL for the tasks whose engine is gpu
 *   STEP 6   back to runs                     each run picks up the files of its embedding task
 *
 * Runs share tasks, as in EMBED_GEX: each step turns the runs into tasks and drops the duplicates, and a task joins
 * the product of the step before it by that task's id (many tasks to one), or reads the counts object when it is its
 * run's first step. The two routes share their selection and TF-IDF when they agree on them, and two spectral runs
 * that differ only in spectral parameters share them too.
 *
 * Running example: examples/samplesheet.csv with examples/runs.yml, --multiome_mode all and --scib, on the pooled
 * dataset atlas.atac (samples S1 and S2), where 2 runs and the scib baseline need 1 task per step, on the default chain
 * (so no SNAPATAC2_SELECTFEATURES_AFTER task). The runs sheet limits spectral to atlas, so S1.atac and S2.atac get lsi
 * only (and no baseline: one batch, so scib does not score them).
 *
 *   run           route          tasks                               engine of the embedding
 *   lsi           atac:lsi       accessible > tfidf > lsi            gpu (--engine auto)
 *   spectral      atac:spectral  accessible > tfidf > spectral       gpu (the runs sheet)
 *   lsi_baseline  atac:lsi       the same tasks as lsi (scib's reference)
 *
 * Run names and task names are separate: the planner names a step's task after the step alone when the step has one
 * setting, so the run atlas.atac.lsi and the task atlas.atac.lsi read the same.
 */
workflow EMBED_ATAC {
    take:
    runs: Channel<Run>  // 10: one per run and ATAC dataset, and the baselines of atlas.atac and atlas.shared.atac, e.g.
                        // atlas.atac.spectral

    main:
    // STEP 1: SNAPATAC2_SELECTFEATURES_BEFORE, once per selection task on the counts (a run whose first step is
    // accessible)
    // before_tasks: record(id, adata, nnz, args), 1 on atlas.atac: atlas.atac.accessible, which all 3 runs name.
    // unique keeps one per task.
    before_tasks = runs.filter { r -> r.steps[0] == 'accessible' }
        .map { r -> record(id: taskId(r, 'accessible'), adata: r.adata, nnz: r.nnz, args: accessibleArgs(r.params)) }
        .unique()
    // before: record(id, selected, summary), 1 on atlas.atac: atlas.atac.accessible
    // (atlas.atac.accessible.selectfeatures.h5ad: every peak with var['selected'], no cells)
    before = SNAPATAC2_SELECTFEATURES_BEFORE(
        before_tasks.map { t -> record(id: t.id, nnz: t.nnz, adata: t.adata,
                                       snapatac2_selectfeatures_args: t.args, output_prefix: t.id) }
    )
    // masks: product record(upstream, matrix, selected, summaries), 1 on atlas.atac: atlas.atac.accessible's mask,
    // which the next step of its runs joins by this task's id
    masks = before.map { o -> record(upstream: o.id, matrix: null, selected: o.selected, summaries: [o.summary]) }

    // STEP 2: ATAC_TFIDF, once per TF-IDF task
    // tfidf_tasks: record(id, upstream, adata, nnz, args), 1 on atlas.atac: atlas.atac.tfidf, whose upstream is
    // atlas.atac.accessible (null when TF-IDF is its runs' first step)
    tfidf_tasks = runs.filter { r -> 'tfidf' in r.steps }
        .map { r -> record(id: taskId(r, 'tfidf'), upstream: upstreamId(r, 'tfidf'), adata: r.adata, nnz: r.nnz,
                           args: tfidfArgs(r.params)) }
        .unique()
    // tfidf_inputs: record(id, adata, nnz, args, selected, summaries), 1 on atlas.atac: each task with its selection
    // task's mask and summaries, joined by that task's id, or none of them for a first step
    tfidf_inputs = tfidf_tasks.filter { t -> t.upstream == null }
        .map { t -> record(id: t.id, adata: t.adata, nnz: t.nnz, args: t.args, selected: null, summaries: []) }
        .mix(tfidf_tasks.filter { t -> t.upstream != null }.join(masks, by: 'upstream')
            .map { t -> record(id: t.id, adata: t.adata, nnz: t.nnz, args: t.args, selected: t.selected,
                               summaries: t.summaries) })
    // normalized: record(id, normalized, summary), 1 on atlas.atac: atlas.atac.tfidf
    // (atlas.atac.tfidf.tfidf.h5ad: TF-IDF of the selected peaks)
    normalized = ATAC_TFIDF(
        tfidf_inputs.map { t -> record(id: t.id, nnz: t.nnz, adata: t.adata, selected: t.selected,
                                       atac_tfidf_args: t.args, output_prefix: t.id) }
    )
    // matrices: product, 1 on atlas.atac: atlas.atac.tfidf's object, its output joined back on its input by id
    matrices = tfidf_inputs.join(normalized.map { o -> record(id: o.id, normalized: o.normalized, summary: o.summary) },
                                 by: 'id')
        .map { t -> record(upstream: t.id, matrix: t.normalized, selected: null, summaries: t.summaries + [t.summary]) }

    // STEP 3: SNAPATAC2_SELECTFEATURES_AFTER, once per selection task on TF-IDF
    // after_tasks: record(id, upstream, adata, nnz, args), none on atlas.atac; a run with select_on normalized would
    // give one, e.g. atlas.atac.accessible-02, whose upstream is a TF-IDF of every peak
    after_tasks = runs.filter { r -> 'accessible' in r.steps && r.steps[0] != 'accessible' }
        .map { r -> record(id: taskId(r, 'accessible'), upstream: upstreamId(r, 'accessible'), adata: r.adata,
                           nnz: r.nnz, args: accessibleArgs(r.params)) }
        .unique()
    // after_inputs: each task with its TF-IDF task's product, joined by that task's id (many to one)
    after_inputs = after_tasks.join(matrices, by: 'upstream')
    // after: record(id, selected, summary), one per task (atlas.atac.accessible-02.selectfeatures.h5ad: the
    // selected peaks of the TF-IDF object)
    after = SNAPATAC2_SELECTFEATURES_AFTER(
        after_inputs.map { t -> record(id: t.id, nnz: t.nnz, adata: t.matrix,
                                       snapatac2_selectfeatures_args: t.args, output_prefix: t.id) }
    )
    // subsets: product, one per task, its output joined back on its input by id
    subsets = after_inputs.join(after.map { o -> record(id: o.id, subset: o.selected, summary: o.summary) }, by: 'id')
        .map { t -> record(upstream: t.id, matrix: t.subset, selected: null, summaries: t.summaries + [t.summary]) }
    // products: every product an embedding can read, 1 on atlas.atac (masks, matrices and subsets)
    products = masks.mix(matrices).mix(subsets)

    // STEP 4: ATAC_LSI or CUPY_LSI, once per LSI task, by its engine
    // lsi_tasks: record(id, upstream, adata, nnz, args, engine), 1 on atlas.atac: atlas.atac.lsi, whose upstream is
    // atlas.atac.tfidf
    lsi_tasks = runs.filter { r -> 'lsi' in r.steps }
        .map { r -> record(id: taskId(r, 'lsi'), upstream: upstreamId(r, 'lsi'), adata: r.adata, nnz: r.nnz,
                           args: lsiArgs(r.params), engine: r.params['lsi_engine']) }
        .unique()
    // lsi_inputs: record(id, upstream, adata, nnz, args, engine, matrix, selected, summaries), 1 on atlas.atac: each
    // task with the product of the step before it, joined by that task's id, or none when LSI is its runs' only step
    lsi_inputs = lsi_tasks.filter { t -> t.upstream == null }
        .map { t -> record(id: t.id, upstream: null, adata: t.adata, nnz: t.nnz, args: t.args, engine: t.engine,
                           matrix: null, selected: null, summaries: []) }
        .mix(lsi_tasks.filter { t -> t.upstream != null }.join(products, by: 'upstream')
            .map { t -> record(id: t.id, upstream: t.upstream, adata: t.adata, nnz: t.nnz, args: t.args,
                               engine: t.engine, matrix: t.matrix, selected: t.selected, summaries: t.summaries) })
    // lsi: record(id, embedding, summary), 1 on atlas.atac: atlas.atac.lsi (atlas.atac.lsi.lsi.h5ad), on the
    // product's matrix, else the counts object (with the mask, if any): the CPU tasks' outputs and the GPU tasks'
    // (atlas.atac.lsi, whose engine is gpu)
    lsi_cpu = ATAC_LSI(
        lsi_inputs.filter { t -> t.engine != 'gpu' }
            .map { t -> record(id: t.id, nnz: t.nnz, adata: t.matrix ?: t.adata, selected: t.selected,
                               atac_lsi_args: t.args, output_prefix: t.id) }
    )
    lsi_gpu = CUPY_LSI(
        lsi_inputs.filter { t -> t.engine == 'gpu' }
            .map { t -> record(id: t.id, nnz: t.nnz, adata: t.matrix ?: t.adata, selected: t.selected,
                               cupy_lsi_args: t.args, output_prefix: t.id) }
    )
    lsi = lsi_cpu.mix(lsi_gpu)

    // STEP 5: SNAPATAC2_SPECTRAL or CUPY_SPECTRAL, once per spectral task, by its engine
    // spectral_tasks: record(id, upstream, adata, nnz, args, engine), 1 on atlas.atac: atlas.atac.spectral, whose
    // upstream is atlas.atac.tfidf
    spectral_tasks = runs.filter { r -> 'spectral' in r.steps }
        .map { r -> record(id: taskId(r, 'spectral'), upstream: upstreamId(r, 'spectral'), adata: r.adata,
                           nnz: r.nnz, args: spectralArgs(r.params), engine: r.params['spectral_engine']) }
        .unique()
    // spectral_inputs: as lsi_inputs, 1 on atlas.atac
    spectral_inputs = spectral_tasks.filter { t -> t.upstream == null }
        .map { t -> record(id: t.id, upstream: null, adata: t.adata, nnz: t.nnz, args: t.args, engine: t.engine,
                           matrix: null, selected: null, summaries: []) }
        .mix(spectral_tasks.filter { t -> t.upstream != null }.join(products, by: 'upstream')
            .map { t -> record(id: t.id, upstream: t.upstream, adata: t.adata, nnz: t.nnz, args: t.args,
                               engine: t.engine, matrix: t.matrix, selected: t.selected, summaries: t.summaries) })
    // spectral: record(id, embedding, summary), 1 on atlas.atac: atlas.atac.spectral (GPU), as lsi
    spectral_cpu = SNAPATAC2_SPECTRAL(
        spectral_inputs.filter { t -> t.engine != 'gpu' }
            .map { t -> record(id: t.id, nnz: t.nnz, adata: t.matrix ?: t.adata, selected: t.selected,
                               snapatac2_spectral_args: t.args, output_prefix: t.id) }
    )
    spectral_gpu = CUPY_SPECTRAL(
        spectral_inputs.filter { t -> t.engine == 'gpu' }
            .map { t -> record(id: t.id, nnz: t.nnz, adata: t.matrix ?: t.adata, selected: t.selected,
                               cupy_spectral_args: t.args, output_prefix: t.id) }
    )
    spectral = spectral_cpu.mix(spectral_gpu)

    // embedded: record(task, key, embedding, summaries, processed, processed_task, selected), one per embedding task,
    // 2 on atlas.atac: atlas.atac.lsi (X_lsi) and atlas.atac.spectral (X_spectral), each output joined back on its
    // input by id, with the matrix it read and the task that wrote it (atlas.atac.tfidf), none when it read the
    // counts, and the mask it read the matrix through, if any
    embedded = lsi_inputs.join(lsi.map { o -> record(id: o.id, key: 'X_lsi', embedding: o.embedding, summary: o.summary) },
                               by: 'id')
        .mix(spectral_inputs.join(spectral.map { o -> record(id: o.id, key: 'X_spectral', embedding: o.embedding,
                                                             summary: o.summary) }, by: 'id'))
        .map { t -> record(task: t.id, key: t.key, embedding: t.embedding, summaries: t.summaries + [t.summary],
                           processed: t.matrix, processed_task: t.matrix ? t.upstream : null,
                           selected: t.selected) }

    emit:
    // STEP 6. Channel<Embedding>, 5, e.g. atlas.atac.spectral: each run with its embedding task's files, its chain's
    // summaries and the matrix it read, joined by task id (many runs to one task: lsi and lsi_baseline get
    // atlas.atac.lsi's)
    embeddings: Channel<Embedding> = runs.filter { r -> r.route in ['atac:lsi', 'atac:spectral'] }
        .map { r -> record(task: taskId(r, routeEmbedding()[r.route]), id: r.id, run: r.run, dataset: r.dataset,
                           unit: r.unit, modality: r.modality, dir: r.dir, route: r.route, steps: r.steps,
                           tasks: r.tasks, params: r.params, adata: r.adata, nnz: r.nnz, n_batches: r.n_batches,
                           n_labels: r.n_labels, n_runs: r.n_runs) }
        .join(embedded, by: 'task')
        .map { e -> record(id: e.id, run: e.run, dataset: e.dataset, unit: e.unit, modality: e.modality, dir: e.dir,
                           route: e.route, steps: e.steps, tasks: e.tasks, task: e.task, key: e.key,
                           embedding: e.embedding, summaries: e.summaries,
                           processed: e.processed, processed_task: e.processed_task, selected: e.selected, graph: null,
                           params: e.params,
                           adata: e.adata, nnz: e.nnz, n_batches: e.n_batches, n_labels: e.n_labels,
                           n_runs: e.n_runs) }
}

// A run's task id for one step: its dataset's id, then the step's task name from the run's `tasks` map
//   taskId(run, 'spectral') on the run spectral of atlas.atac  ->  'atlas.atac.spectral'
def taskId(run: Run, step: String) -> String {
    return "${run.dataset}.${run.tasks[step]}"
}

// The task id of the step before a run's step, whose output it reads, or null for its first step
//   upstreamId(run, 'spectral') on the run spectral of atlas.atac    ->  'atlas.atac.tfidf'
//   upstreamId(run, 'accessible') on the same run                     ->  null
def upstreamId(run: Run, step: String) -> String? {
    def before = stepBefore(run.steps, step)
    return before ? taskId(run, before) : null
}
