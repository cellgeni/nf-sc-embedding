nextflow.enable.types = true

include { SCANPY_HVG as SCANPY_HVG_BEFORE } from '../../../modules/cellgeni/scanpy/hvg'
include { SCANPY_LOG1PNORM } from '../../../modules/cellgeni/scanpy/log1pnorm'
include { SCANPY_HVG as SCANPY_HVG_AFTER } from '../../../modules/cellgeni/scanpy/hvg'
include { SCANPY_REGRESSOUT } from '../../../modules/cellgeni/scanpy/regressout'
include { RAPIDSSINGLECELL_REGRESSOUT } from '../../../modules/cellgeni/rapidssinglecell/regressout'
include { SCANPY_PCA } from '../../../modules/cellgeni/scanpy/pca'
include { RAPIDSSINGLECELL_PCA } from '../../../modules/cellgeni/rapidssinglecell/pca'
include { Run; Embedding } from '../../../workflows/types'
include { hvgArgs; log1pnormArgs; pcaArgs; regressArgs; stepBefore } from '../../../workflows/routes'

/*
 * EMBED_GEX: the gex routes, from runs to embeddings. A run's steps (workflows/routes.nf, runSteps) are
 *   gex:pca  [hvg on the counts] [log1pnorm] [hvg on the normalised values] [regress] pca
 * where normalize: and select: leave steps out, select_on places the selection and regress: adds the residual
 * regression; the default is log1pnorm > hvg > pca. A run that integrates (integrate: harmony) gets its PCA here, and
 * INTEGRATE corrects it.
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/developers/flow.md
 *
 *   STEP 1   SCANPY_HVG_BEFORE  once per HVG task on the counts (select_on counts): a gene mask (var['selected'],
 *                               no cells)
 *   STEP 2   SCANPY_LOG1PNORM   once per normalisation task: every gene, or those of its HVG task's mask,
 *                               normalised to a total count and log1p-transformed
 *   STEP 3   SCANPY_HVG_AFTER   once per HVG task on the normalised values: the selected genes of its normalisation
 *                               task's object
 *   STEP 4   SCANPY_REGRESSOUT  once per regression task (regress: obs columns): the residuals of the matrix the step
 *                               before it wrote, a dense X; RAPIDSSINGLECELL_REGRESSOUT for the tasks whose engine is
 *                               gpu (regress_engine)
 *   STEP 5   SCANPY_PCA         once per PCA task, on what the step before it wrote, or on the counts;
 *            RAPIDSSINGLECELL_PCA for the tasks whose engine is gpu (pca_engine)
 *   STEP 6   back to runs       each run picks up its PCA task's files
 *
 * Runs share tasks. Two runs whose parameters agree on a step, and on every step before it in the same order, get
 * the same task name for that step (planned in workflows/routes.nf, `nameTasks`). So each step first turns the runs
 * into tasks and drops the duplicates. A task joins what the step before it wrote by that task's id (many tasks to
 * one), or reads the counts object when it is its run's first step. Each output becomes a product: the task's id
 * (upstream, for the tasks after it), the matrix it wrote or the mask (selected), and the summaries of its chain up to
 * it. Step 6 hands each PCA task's output to every run that named it.
 *
 * Running example: examples/samplesheet.csv with examples/runs.yml, --multiome_mode all and --scib, on the pooled
 * dataset atlas.gex, where 5 runs and the scib baseline need 1 normalisation task, 2 HVG tasks and 4 PCA tasks, all on
 * the default chain log1pnorm > hvg > pca (so no SCANPY_HVG_BEFORE or regression task):
 *
 *   run           hvg_n_top_genes  pca_n_comps  tasks
 *   pca           5000             50           log1pnorm > hvg-01 > pca-01
 *   pca_grid-01   2000             30           log1pnorm > hvg-02 > pca-02
 *   pca_grid-02   2000             50           log1pnorm > hvg-02 > pca-03
 *   pca_grid-03   5000             30           log1pnorm > hvg-01 > pca-04
 *   pca_grid-04   5000             50           log1pnorm > hvg-01 > pca-01   the same values as pca, so the same tasks
 *   pca_baseline  5000             50           log1pnorm > hvg-01 > pca-01   scib's reference: the same values as pca
 */
workflow EMBED_GEX {
    take:
    runs: Channel<Run>  // 49: one per run and gex dataset, and the baselines of atlas.gex and atlas.shared.gex, e.g.
                        // atlas.gex.pca_grid-01

    main:
    // STEP 1: SCANPY_HVG_BEFORE, once per HVG task on the counts (a run whose first step is hvg)
    // before_tasks: record(id, adata, nnz, args), none on atlas.gex; a run with select_on counts would give one, e.g.
    // atlas.gex.hvg-03. Runs that share a task give the same record: unique keeps one.
    before_tasks = runs.filter { r -> r.steps[0] == 'hvg' }
        .map { r -> record(id: taskId(r, 'hvg'), adata: r.adata, nnz: r.nnz, args: hvgArgs(r.params)) }
        .unique()
    // before: record(id, selected, summary), one per task (atlas.gex.hvg-03.hvg.h5ad: every gene with
    // var['selected'], no cells)
    before = SCANPY_HVG_BEFORE(
        before_tasks.map { t -> record(id: t.id, nnz: t.nnz, adata: t.adata, normalized: null,
                                       scanpy_hvg_args: t.args, output_prefix: t.id) }
    )
    // masks: product record(upstream, matrix, selected, summaries), one per task: its gene mask, which the next step
    // of its runs joins by this task's id
    masks = before.map { o -> record(upstream: o.id, matrix: null, selected: o.selected, summaries: [o.summary]) }

    // STEP 2: SCANPY_LOG1PNORM, once per normalisation task
    // norm_tasks: record(id, upstream, adata, nnz, args), 1 on atlas.gex: atlas.gex.log1pnorm, its runs' first step
    // (upstream null). After a selection on the counts, upstream is that HVG task, e.g. atlas.gex.hvg-03.
    norm_tasks = runs.filter { r -> 'log1pnorm' in r.steps }
        .map { r -> record(id: taskId(r, 'log1pnorm'), upstream: upstreamId(r, 'log1pnorm'), adata: r.adata,
                           nnz: r.nnz, args: log1pnormArgs(r.params)) }
        .unique()
    // norm_inputs: record(id, adata, nnz, args, selected, summaries), 1 on atlas.gex: each task with its HVG task's
    // mask and summaries, joined by that task's id, or none of them for a first step
    norm_inputs = norm_tasks.filter { t -> t.upstream == null }
        .map { t -> record(id: t.id, adata: t.adata, nnz: t.nnz, args: t.args, selected: null, summaries: []) }
        .mix(norm_tasks.filter { t -> t.upstream != null }.join(masks, by: 'upstream')
            .map { t -> record(id: t.id, adata: t.adata, nnz: t.nnz, args: t.args, selected: t.selected,
                               summaries: t.summaries) })
    // normalized: record(id, normalized, summary), 1 on atlas.gex: atlas.gex.log1pnorm
    // (atlas.gex.log1pnorm.log1pnorm.h5ad: every gene, X log-normalised)
    normalized = SCANPY_LOG1PNORM(
        norm_inputs.map { t -> record(id: t.id, nnz: t.nnz, adata: t.adata, selected: t.selected,
                                      scanpy_log1pnorm_args: t.args, output_prefix: t.id) }
    )
    // matrices: product, 1 on atlas.gex: atlas.gex.log1pnorm's object, its output joined back on its input by id
    matrices = norm_inputs.join(normalized.map { o -> record(id: o.id, normalized: o.normalized, summary: o.summary) },
                                by: 'id')
        .map { t -> record(upstream: t.id, matrix: t.normalized, selected: null, summaries: t.summaries + [t.summary]) }

    // STEP 3: SCANPY_HVG_AFTER, once per HVG task on the normalised values
    // after_tasks: record(id, upstream, adata, nnz, args), 2 on atlas.gex, e.g. atlas.gex.hvg-02, whose upstream is
    // atlas.gex.log1pnorm
    after_tasks = runs.filter { r -> 'hvg' in r.steps && r.steps[0] != 'hvg' }
        .map { r -> record(id: taskId(r, 'hvg'), upstream: upstreamId(r, 'hvg'), adata: r.adata, nnz: r.nnz,
                           args: hvgArgs(r.params)) }
        .unique()
    // after_inputs: each task with its normalisation task's product, joined by that task's id (many to one)
    after_inputs = after_tasks.join(matrices, by: 'upstream')
    // after: record(id, selected, summary), 2 on atlas.gex, e.g. atlas.gex.hvg-02 (atlas.gex.hvg-02.hvg.h5ad:
    // the 2,000 selected genes of atlas.gex.log1pnorm's object)
    after = SCANPY_HVG_AFTER(
        after_inputs.map { t -> record(id: t.id, nnz: t.nnz, adata: t.adata, normalized: t.matrix,
                                       scanpy_hvg_args: t.args, output_prefix: t.id) }
    )
    // subsets: product, 2 on atlas.gex, e.g. atlas.gex.hvg-02's genes, its output joined back on its input by id
    subsets = after_inputs.join(after.map { o -> record(id: o.id, subset: o.selected, summary: o.summary) }, by: 'id')
        .map { t -> record(upstream: t.id, matrix: t.subset, selected: null, summaries: t.summaries + [t.summary]) }

    // STEP 4: SCANPY_REGRESSOUT or RAPIDSSINGLECELL_REGRESSOUT, once per regression task, by its engine
    // regress_tasks: record(id, upstream, adata, nnz, args, engine), none on atlas.gex; a run with regress:
    // total_counts would give one, e.g. atlas.gex.regress, whose upstream is atlas.gex.hvg-01
    regress_tasks = runs.filter { r -> 'regress' in r.steps }
        .map { r -> record(id: taskId(r, 'regress'), upstream: upstreamId(r, 'regress'), adata: r.adata, nnz: r.nnz,
                           args: regressArgs(r.params), engine: r.params['regress_engine']) }
        .unique()
    // regress_inputs: each task with the product of the step before it, joined by that task's id, or none for a run
    // whose first step is the regression (it reads the counts)
    regress_inputs = regress_tasks.filter { t -> t.upstream == null }
        .map { t -> record(id: t.id, adata: t.adata, nnz: t.nnz, args: t.args, engine: t.engine, matrix: null,
                           selected: null, summaries: []) }
        .mix(regress_tasks.filter { t -> t.upstream != null }.join(masks.mix(matrices).mix(subsets), by: 'upstream')
            .map { t -> record(id: t.id, adata: t.adata, nnz: t.nnz, args: t.args, engine: t.engine, matrix: t.matrix,
                               selected: t.selected, summaries: t.summaries) })
    // regressed_out: record(id, regressed, summary), e.g. atlas.gex.regress (atlas.gex.regress.regress.h5ad: the
    // residuals of hvg-01's genes, dense), from the CPU tasks and the GPU ones
    regressed_cpu = SCANPY_REGRESSOUT(
        regress_inputs.filter { t -> t.engine != 'gpu' }
            .map { t -> record(id: t.id, nnz: t.nnz, adata: t.adata, matrix: t.matrix, selected: t.selected,
                               scanpy_regressout_args: t.args, output_prefix: t.id) }
    )
    regressed_gpu = RAPIDSSINGLECELL_REGRESSOUT(
        regress_inputs.filter { t -> t.engine == 'gpu' }
            .map { t -> record(id: t.id, nnz: t.nnz, adata: t.adata, matrix: t.matrix, selected: t.selected,
                               rapidssinglecell_regressout_args: t.args, output_prefix: t.id) }
    )
    // residuals: product, e.g. atlas.gex.regress's residuals, its output joined back on its input by id
    residuals = regress_inputs.join(regressed_cpu.mix(regressed_gpu)
                                        .map { o -> record(id: o.id, regressed: o.regressed, summary: o.summary) },
                                    by: 'id')
        .map { t -> record(upstream: t.id, matrix: t.regressed, selected: null, summaries: t.summaries + [t.summary]) }

    // STEP 5: SCANPY_PCA or RAPIDSSINGLECELL_PCA, once per PCA task, by its engine
    // pca_tasks: record(id, upstream, adata, nnz, args, engine), 4 on atlas.gex, e.g. atlas.gex.pca-02, whose
    // upstream is atlas.gex.hvg-02
    pca_tasks = runs.filter { r -> 'pca' in r.steps }
        .map { r -> record(id: taskId(r, 'pca'), upstream: upstreamId(r, 'pca'), adata: r.adata, nnz: r.nnz,
                           args: pcaArgs(r.params), engine: r.params['pca_engine']) }
        .unique()
    // pca_inputs: record(id, upstream, adata, nnz, args, engine, matrix, selected, summaries), 4 on atlas.gex: each
    // task with the product of the step before it (a mask, a normalised object, its selected genes or their
    // residuals), joined by that task's id, or none for a run whose only step is PCA (normalize none, select none)
    pca_inputs = pca_tasks.filter { t -> t.upstream == null }
        .map { t -> record(id: t.id, upstream: null, adata: t.adata, nnz: t.nnz, args: t.args, engine: t.engine,
                           matrix: null, selected: null, summaries: []) }
        .mix(pca_tasks.filter { t -> t.upstream != null }
            .join(masks.mix(matrices).mix(subsets).mix(residuals), by: 'upstream')
            .map { t -> record(id: t.id, upstream: t.upstream, adata: t.adata, nnz: t.nnz, args: t.args,
                               engine: t.engine, matrix: t.matrix, selected: t.selected, summaries: t.summaries) })
    // pca: record(id, embedding, summary), 4 on atlas.gex, e.g. atlas.gex.pca-02 (atlas.gex.pca-02.pca.h5ad:
    // cell names, obsm['X_pca'], the genes with varm['PCs']), on the product's matrix, else the counts object (with
    // the mask, if any): the CPU tasks' outputs and the GPU tasks' (none on atlas.gex, where pca_engine is cpu)
    pca_cpu = SCANPY_PCA(
        pca_inputs.filter { t -> t.engine != 'gpu' }
            .map { t -> record(id: t.id, nnz: t.nnz, adata: t.matrix ?: t.adata, selected: t.selected,
                               scanpy_pca_args: t.args, output_prefix: t.id) }
    )
    pca_gpu = RAPIDSSINGLECELL_PCA(
        pca_inputs.filter { t -> t.engine == 'gpu' }
            .map { t -> record(id: t.id, nnz: t.nnz, adata: t.matrix ?: t.adata, selected: t.selected,
                               rapidssinglecell_pca_args: t.args, output_prefix: t.id) }
    )
    pca = pca_cpu.mix(pca_gpu)
    // embedded: record(task, embedding, summaries, processed, processed_task, selected), 4 on atlas.gex, e.g.
    // atlas.gex.pca-02: its output joined back on its input by id, with the matrix it read and the task that wrote it
    // (atlas.gex.hvg-02), none when it read the counts, and the mask it read the matrix through, if any
    embedded = pca_inputs.join(pca.map { o -> record(id: o.id, embedding: o.embedding, summary: o.summary) }, by: 'id')
        .map { t -> record(task: t.id, embedding: t.embedding, summaries: t.summaries + [t.summary],
                           processed: t.matrix, processed_task: t.matrix ? t.upstream : null,
                           selected: t.selected) }

    emit:
    // STEP 6. Channel<Embedding>, 33, e.g. atlas.gex.pca_grid-01: each gex:pca run with its PCA task's files, its
    // chain's summaries and the matrix it read, joined by task id (many runs to one task: pca, pca_grid-04 and
    // pca_baseline get atlas.gex.pca-01's)
    embeddings: Channel<Embedding> = runs.filter { r -> r.route == 'gex:pca' }
        .map { r -> record(task: taskId(r, 'pca'), id: r.id, run: r.run, dataset: r.dataset, unit: r.unit,
                           modality: r.modality, dir: r.dir, route: r.route, steps: r.steps, tasks: r.tasks,
                           params: r.params, adata: r.adata, nnz: r.nnz, n_batches: r.n_batches,
                           n_labels: r.n_labels, n_runs: r.n_runs) }
        .join(embedded, by: 'task')
        .map { e -> record(id: e.id, run: e.run, dataset: e.dataset, unit: e.unit, modality: e.modality, dir: e.dir,
                           route: e.route, steps: e.steps, tasks: e.tasks, task: e.task, key: 'X_pca',
                           embedding: e.embedding, summaries: e.summaries,
                           processed: e.processed, processed_task: e.processed_task, selected: e.selected, graph: null,
                           params: e.params,
                           adata: e.adata, nnz: e.nnz, n_batches: e.n_batches, n_labels: e.n_labels,
                           n_runs: e.n_runs) }
}

// A run's task id for one step: its dataset's id, then the step's task name from the run's `tasks` map.
// Task names repeat across datasets (every dataset has a log1pnorm), so the dataset makes the id unique.
//   taskId(run, 'pca') on the run pca_grid-01 of atlas.gex  ->  'atlas.gex' + '.' + 'pca-02'  ->  'atlas.gex.pca-02'
def taskId(run: Run, step: String) -> String {
    return "${run.dataset}.${run.tasks[step]}"
}

// The task id of the step before a run's step, whose output it reads, or null for its first step
//   upstreamId(run, 'pca') on the run pca_grid-01 of atlas.gex   ->  'atlas.gex.hvg-02'
//   upstreamId(run, 'log1pnorm') on the same run                 ->  null
def upstreamId(run: Run, step: String) -> String? {
    def before = stepBefore(run.steps, step)
    return before ? taskId(run, before) : null
}
