nextflow.enable.types = true

include { SCANPY_PREPROCESS } from '../../../modules/cellgeni/scanpy/preprocess'
include { SCANPY_PCA } from '../../../modules/cellgeni/scanpy/pca'
include { Run; Dataset; Embedding } from '../../../workflows/types'
include { preprocessArgs; pcaArgs } from '../../../workflows/routes'

/*
 * RNA routes. Each step runs once per distinct task id (<dataset>.<task name>, see workflows/routes.nf): runs that
 * resolve a step, and the steps before it, to the same parameters share its task, and its output fans back out to
 * every one of them by joining on the task id.
 *   rna:pca  preprocess (normalise -> log1p -> HVG) -> PCA
 */
workflow EMBED_RNA {
    take:
    runs: Channel<Run>
    datasets: Channel<Dataset>

    main:
    // nnz, the matrix's stored values, sizes the memory of the steps that load it (conf/modules.config)
    objects = datasets.map { d -> record(dataset: d.id, adata: d.adata, nnz: d.nnz) }

    prepare_tasks = runs.filter { r -> 'preprocess' in r.steps }
        .map { r -> record(id: taskId(r, 'preprocess'), dataset: r.dataset, args: preprocessArgs(r.params),
                           engine: r.params['preprocess_engine']) }
        .unique()
    prepared = SCANPY_PREPROCESS(
        prepare_tasks.join(objects, by: 'dataset')
            .map { t -> record(id: t.id, meta: record(engine: t.engine, nnz: t.nnz), adata: t.adata,
                               scanpy_preprocess_args: t.args, output_prefix: t.id) }
    )

    pca_tasks = runs.filter { r -> 'pca' in r.steps }
        .map { r -> record(id: taskId(r, 'pca'), upstream: taskId(r, 'preprocess'), args: pcaArgs(r.params),
                           engine: r.params['pca_engine']) }
        .unique()
    pca = SCANPY_PCA(
        pca_tasks.join(prepared.map { p -> record(upstream: p.id, prepared: p.prepared) }, by: 'upstream')
            .map { t -> record(id: t.id, meta: record(engine: t.engine), adata: t.prepared, scanpy_pca_args: t.args,
                               output_prefix: t.id) }
    )

    embeddings = runs.filter { r -> r.route == 'rna:pca' }
        .map { r -> record(task: taskId(r, 'pca'), id: r.id, run: r.run, dataset: r.dataset, modality: r.modality,
                           route: r.route) }
        .join(pca.map { p -> record(task: p.id, embedding: p.embedding, summary: p.summary) }, by: 'task')
        .map { e -> record(id: e.id, run: e.run, dataset: e.dataset, modality: e.modality, route: e.route,
                           task: e.task, key: 'X_pca', embedding: e.embedding, summary: e.summary) }

    emit:
    embeddings: Channel<Embedding> = embeddings
}

def taskId(run: Run, step: String) -> String {
    return "${run.dataset}.${run.tasks[step]}"
}
