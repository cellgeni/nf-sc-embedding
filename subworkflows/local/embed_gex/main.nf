nextflow.enable.types = true

include { SCANPY_PREPROCESS } from '../../../modules/cellgeni/scanpy/preprocess'
include { SCANPY_PCA } from '../../../modules/cellgeni/scanpy/pca'
include { Run; Embedding } from '../../../workflows/types'
include { preprocessArgs; pcaArgs } from '../../../workflows/routes'

/*
 * EMBED_GEX: the gex routes, from runs to embeddings.
 *   gex:pca  preprocess (normalise -> log1p -> HVG) -> PCA
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/developers/flow.md
 *
 *   STEP 1   SCANPY_PREPROCESS  once per preprocess task: normalised, log1p, HVG-only object
 *   STEP 2   SCANPY_PCA         once per PCA task, on its preprocess task's object: a slim object with X_pca
 *   STEP 3   back to runs       each run picks up its PCA task's files
 *
 * Runs share tasks. Two runs whose parameters agree on a step, and on every step before it, get the same task name
 * for that step (planned in workflows/routes.nf, `nameTasks`). So steps 1 and 2 first turn the runs into tasks and
 * drop the duplicates, and step 3 hands each task's output to every run that named it.
 *
 * Running example: examples/samplesheet.csv with examples/runs.yml and --scib, on the pooled dataset atlas.gex,
 * where 5 runs and the scib baseline need 2 preprocess tasks and 4 PCA tasks:
 *
 *   run           hvg_n_top_genes  pca_n_comps  preprocess task  PCA task
 *   pca           5000             50           preprocess-01    pca-01
 *   pca_grid-01   2000             30           preprocess-02    pca-02
 *   pca_grid-02   2000             50           preprocess-02    pca-03
 *   pca_grid-03   5000             30           preprocess-01    pca-04
 *   pca_grid-04   5000             50           preprocess-01    pca-01   the same values as pca, so the same tasks
 *   pca_baseline  5000             50           preprocess-01    pca-01   scib's reference: the same values as pca
 */
workflow EMBED_GEX {
    take:
    runs: Channel<Run>  // 33: one per run and gex dataset, and atlas.gex's baseline, e.g. atlas.gex.pca_grid-01

    main:
    // STEP 1: SCANPY_PREPROCESS, once per preprocess task
    // prepare_tasks: record(id, adata, nnz, args, engine), 2 on atlas.gex, e.g. atlas.gex.preprocess-02. Runs that
    // share a task give the same record: unique keeps one.
    prepare_tasks = runs.filter { r -> 'preprocess' in r.steps }
        .map { r -> record(id: taskId(r, 'preprocess'), adata: r.adata, nnz: r.nnz, args: preprocessArgs(r.params),
                           engine: r.params['preprocess_engine']) }
        .unique()
    // prepared: record(id, meta, prepared, summary), 2 on atlas.gex, e.g. atlas.gex.preprocess-02
    // (atlas.gex.preprocess-02.preprocess.h5ad: HVGs only, X log-normalised, layers['counts'])
    prepared = SCANPY_PREPROCESS(
        prepare_tasks.map { t -> record(id: t.id, meta: record(engine: t.engine, nnz: t.nnz), adata: t.adata,
                                        scanpy_preprocess_args: t.args, output_prefix: t.id) }
    )

    // STEP 2: SCANPY_PCA, once per PCA task, on its preprocess task's object
    // pca_tasks: record(id, upstream, args, engine), 4 on atlas.gex, e.g. atlas.gex.pca-02, whose upstream is
    // atlas.gex.preprocess-02. unique keeps one record per task.
    pca_tasks = runs.filter { r -> 'pca' in r.steps }
        .map { r -> record(id: taskId(r, 'pca'), upstream: taskId(r, 'preprocess'), args: pcaArgs(r.params),
                           engine: r.params['pca_engine']) }
        .unique()
    // pca: record(id, meta, embedding, summary), 4 on atlas.gex, e.g. atlas.gex.pca-02 (atlas.gex.pca-02.pca.h5ad:
    // cell names, obsm['X_pca'], the genes with varm['PCs']). Each task gets its upstream's object, joined by the
    // preprocess task's id (many PCA tasks to one preprocess task).
    pca = SCANPY_PCA(
        pca_tasks.join(prepared.map { p -> record(upstream: p.id, prepared: p.prepared) }, by: 'upstream')
            .map { t -> record(id: t.id, meta: record(engine: t.engine), adata: t.prepared, scanpy_pca_args: t.args,
                               output_prefix: t.id) }
    )

    emit:
    // STEP 3. Channel<Embedding>, 33, e.g. atlas.gex.pca_grid-01: each gex:pca run with its PCA task's files and
    // summary, joined by task id (many runs to one task: pca, pca_grid-04 and pca_baseline get atlas.gex.pca-01's),
    // then its preprocess task's summary, joined by that task's id (many to one)
    embeddings: Channel<Embedding> = runs.filter { r -> r.route == 'gex:pca' }
        .map { r -> record(task: taskId(r, 'pca'), upstream: taskId(r, 'preprocess'), id: r.id, run: r.run,
                           dataset: r.dataset, modality: r.modality, dir: r.dir, route: r.route, params: r.params,
                           adata: r.adata, nnz: r.nnz, n_batches: r.n_batches, n_runs: r.n_runs) }
        .join(pca.map { p -> record(task: p.id, embedding: p.embedding, summary: p.summary) }, by: 'task')
        .join(prepared.map { p -> record(upstream: p.id, upstream_summary: p.summary) }, by: 'upstream')
        .map { e -> record(id: e.id, run: e.run, dataset: e.dataset, modality: e.modality, dir: e.dir, route: e.route,
                           task: e.task, key: 'X_pca', embedding: e.embedding,
                           summaries: [e.upstream_summary, e.summary], params: e.params, adata: e.adata, nnz: e.nnz,
                           n_batches: e.n_batches, n_runs: e.n_runs) }
}

// A run's task id for one step: its dataset's id, then the step's task name from the run's `tasks` map.
// Task names repeat across datasets (every dataset has a preprocess-01), so the dataset makes the id unique.
//   taskId(run, 'pca') on the run pca_grid-01 of atlas.gex  ->  'atlas.gex' + '.' + 'pca-02'  ->  'atlas.gex.pca-02'
def taskId(run: Run, step: String) -> String {
    return "${run.dataset}.${run.tasks[step]}"
}
