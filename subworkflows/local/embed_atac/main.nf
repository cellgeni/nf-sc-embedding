nextflow.enable.types = true

include { ATAC_LSI } from '../../../modules/cellgeni/atac/lsi'
include { SNAPATAC2_SELECTFEATURES } from '../../../modules/cellgeni/snapatac2/selectfeatures'
include { SNAPATAC2_SPECTRAL } from '../../../modules/cellgeni/snapatac2/spectral'
include { Run; Embedding } from '../../../workflows/types'
include { lsiArgs; selectArgs; spectralArgs } from '../../../workflows/routes'

/*
 * EMBED_ATAC: the ATAC routes, from runs to embeddings.
 *   atac:lsi       feature selection -> TF-IDF -> SVD
 *   atac:spectral  feature selection -> spectral embedding
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/developers/flow.md
 *
 *   STEP 1   SNAPATAC2_SELECTFEATURES  once per feature-selection task: a feature mask (var['selected'], no cells)
 *   STEP 2   ATAC_LSI                  once per LSI task, on the counts and its feature-selection task's mask: a slim
 *                                      object with X_lsi
 *   STEP 3   SNAPATAC2_SPECTRAL        once per spectral task, on the counts and its feature-selection task's mask:
 *                                      a slim object with X_spectral
 *   STEP 4   back to runs              each run picks up the files of its route's last task
 *
 * Runs share tasks, as in EMBED_GEX. Two runs whose parameters agree on a step, and on every step before it, get the
 * same task name for that step (planned in workflows/routes.nf, `nameTasks`). So steps 1 to 3 first turn the runs
 * into tasks and drop the duplicates, and step 4 hands each task's output to every run that named it. The two routes
 * share their feature selection when they select with the same parameters, and two spectral runs that differ only in
 * spectral parameters share one too.
 *
 * Running example: examples/samplesheet.csv with examples/runs.yml and --scib, on the pooled dataset atlas.atac
 * (samples S1 and S2), where 2 runs and the scib baseline need 1 task per step. The runs sheet limits spectral to
 * atlas, so S1.atac and S2.atac get lsi only (and no baseline: one batch, so scib does not score them).
 *
 *   run           route          step: task name                                     engine
 *   lsi           atac:lsi       selectfeatures: selectfeatures, lsi: lsi            CPU only, gpu (--engine auto)
 *   spectral      atac:spectral  selectfeatures: selectfeatures, spectral: spectral  CPU only, gpu (the runs sheet)
 *   lsi_baseline  atac:lsi       the same tasks as lsi (scib's reference)            CPU only, gpu
 *
 * Run names and task names are separate: the planner names a step's task after the step alone when the step has one
 * setting, so the run atlas.atac.lsi and the task atlas.atac.lsi read the same.
 */
workflow EMBED_ATAC {
    take:
    runs: Channel<Run>  // 5: one per run and ATAC dataset, and atlas.atac's baseline, e.g. atlas.atac.spectral

    main:
    // STEP 1: SNAPATAC2_SELECTFEATURES, once per feature-selection task
    // select_tasks: record(id, adata, nnz, args), 1 on atlas.atac: atlas.atac.selectfeatures, which all 3 runs name.
    // unique keeps one per task.
    select_tasks = runs.filter { r -> 'selectfeatures' in r.steps }
        .map { r -> record(id: taskId(r, 'selectfeatures'), adata: r.adata, nnz: r.nnz, args: selectArgs(r.params)) }
        .unique()
    // selected: record(id, meta, selected, summary), 1 on atlas.atac: atlas.atac.selectfeatures
    // (atlas.atac.selectfeatures.selectfeatures.h5ad: var['selected'], no cells)
    selected = SNAPATAC2_SELECTFEATURES(
        select_tasks.map { t -> record(id: t.id, meta: record(nnz: t.nnz), adata: t.adata,
                                       snapatac2_selectfeatures_args: t.args, output_prefix: t.id) }
    )
    // masks: record(upstream, selected), 1 on atlas.atac: atlas.atac.selectfeatures, the mask each later task joins
    // by its selection task's id (many tasks to one selection)
    masks = selected.map { s -> record(upstream: s.id, selected: s.selected) }

    // STEP 2: ATAC_LSI, once per LSI task
    // lsi_tasks: record(id, upstream, adata, nnz, args, engine), 1 on atlas.atac: atlas.atac.lsi, whose upstream is
    // atlas.atac.selectfeatures
    lsi_tasks = runs.filter { r -> 'lsi' in r.steps }
        .map { r -> record(id: taskId(r, 'lsi'), upstream: taskId(r, 'selectfeatures'), adata: r.adata, nnz: r.nnz,
                           args: lsiArgs(r.params), engine: r.params['lsi_engine']) }
        .unique()
    // lsi: record(id, meta, embedding, summary), 1 on atlas.atac: atlas.atac.lsi (atlas.atac.lsi.lsi.h5ad)
    lsi = ATAC_LSI(
        lsi_tasks.join(masks, by: 'upstream')
            .map { t -> record(id: t.id, meta: record(engine: t.engine, nnz: t.nnz), adata: t.adata,
                               selected: t.selected, atac_lsi_args: t.args, output_prefix: t.id) }
    )

    // STEP 3: SNAPATAC2_SPECTRAL, once per spectral task
    // spectral_tasks: record(id, upstream, adata, nnz, args, engine), 1 on atlas.atac: atlas.atac.spectral, whose
    // upstream is atlas.atac.selectfeatures
    spectral_tasks = runs.filter { r -> 'spectral' in r.steps }
        .map { r -> record(id: taskId(r, 'spectral'), upstream: taskId(r, 'selectfeatures'), adata: r.adata,
                           nnz: r.nnz, args: spectralArgs(r.params), engine: r.params['spectral_engine']) }
        .unique()
    // spectral: record(id, meta, embedding, summary), 1 on atlas.atac: atlas.atac.spectral
    spectral = SNAPATAC2_SPECTRAL(
        spectral_tasks.join(masks, by: 'upstream')
            .map { t -> record(id: t.id, meta: record(engine: t.engine, nnz: t.nnz), adata: t.adata,
                               selected: t.selected, snapatac2_spectral_args: t.args, output_prefix: t.id) }
    )

    // STEP 4: back to runs
    // outputs: record(task, key, embedding, summary), one per final task, 2 on atlas.atac: atlas.atac.lsi (X_lsi)
    // and atlas.atac.spectral (X_spectral)
    outputs = lsi.map { o -> record(task: o.id, key: 'X_lsi', embedding: o.embedding, summary: o.summary) }
        .mix(spectral.map { o -> record(task: o.id, key: 'X_spectral', embedding: o.embedding, summary: o.summary) })

    emit:
    // Channel<Embedding>, 5, e.g. atlas.atac.spectral: each run with the files and summary of its route's last task,
    // joined by task id (many runs to one task: lsi and lsi_baseline get atlas.atac.lsi's), then its selection
    // task's summary, joined by that task's id (many to one)
    embeddings: Channel<Embedding> = runs.filter { r -> r.route in ['atac:lsi', 'atac:spectral'] }
        .map { r -> record(task: taskId(r, r.steps.last()), upstream: taskId(r, 'selectfeatures'), id: r.id,
                           run: r.run, dataset: r.dataset, modality: r.modality, dir: r.dir, route: r.route,
                           params: r.params, adata: r.adata, nnz: r.nnz, n_batches: r.n_batches, n_runs: r.n_runs) }
        .join(outputs, by: 'task')
        .join(selected.map { s -> record(upstream: s.id, upstream_summary: s.summary) }, by: 'upstream')
        .map { e -> record(id: e.id, run: e.run, dataset: e.dataset, modality: e.modality, dir: e.dir, route: e.route,
                           task: e.task, key: e.key, embedding: e.embedding,
                           summaries: [e.upstream_summary, e.summary], params: e.params, adata: e.adata, nnz: e.nnz,
                           n_batches: e.n_batches, n_runs: e.n_runs) }
}

// A run's task id for one step: its dataset's id, then the step's task name from the run's `tasks` map
//   taskId(run, 'spectral') on the run spectral of atlas.atac  ->  'atlas.atac.spectral'
def taskId(run: Run, step: String) -> String {
    return "${run.dataset}.${run.tasks[step]}"
}
