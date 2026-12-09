nextflow.enable.types = true

include { ATAC_LSI } from '../../../modules/cellgeni/atac/lsi'
include { SNAPATAC2_SELECTFEATURES } from '../../../modules/cellgeni/snapatac2/selectfeatures'
include { SNAPATAC2_SPECTRAL } from '../../../modules/cellgeni/snapatac2/spectral'
include { Run; Dataset; Embedding } from '../../../workflows/types'
include { lsiArgs; selectArgs; spectralArgs } from '../../../workflows/routes'

/*
 * ATAC routes, sharing tasks between runs as EMBED_RNA does.
 *   atac:lsi       TF-IDF -> SVD (one module)
 *   atac:spectral  feature selection -> spectral embedding
 */
workflow EMBED_ATAC {
    take:
    runs: Channel<Run>
    datasets: Channel<Dataset>

    main:
    // nnz, the matrix's stored values, sizes the memory of the steps that load it (conf/modules.config)
    objects = datasets.map { d -> record(dataset: d.id, adata: d.adata, nnz: d.nnz) }

    lsi_tasks = runs.filter { r -> 'lsi' in r.steps }
        .map { r -> record(id: taskId(r, 'lsi'), dataset: r.dataset, args: lsiArgs(r.params),
                           engine: r.params['lsi_engine']) }
        .unique()
    lsi = ATAC_LSI(
        lsi_tasks.join(objects, by: 'dataset')
            .map { t -> record(id: t.id, meta: record(engine: t.engine, nnz: t.nnz), adata: t.adata,
                               atac_lsi_args: t.args, output_prefix: t.id) }
    )

    select_tasks = runs.filter { r -> 'selectfeatures' in r.steps }
        .map { r -> record(id: taskId(r, 'selectfeatures'), dataset: r.dataset, args: selectArgs(r.params)) }
        .unique()
    selected = SNAPATAC2_SELECTFEATURES(
        select_tasks.join(objects, by: 'dataset')
            .map { t -> record(id: t.id, meta: record(nnz: t.nnz), adata: t.adata,
                               snapatac2_selectfeatures_args: t.args, output_prefix: t.id) }
    )
    spectral_tasks = runs.filter { r -> 'spectral' in r.steps }
        .map { r -> record(id: taskId(r, 'spectral'), dataset: r.dataset, upstream: taskId(r, 'selectfeatures'),
                           args: spectralArgs(r.params), engine: r.params['spectral_engine']) }
        .unique()
    spectral = SNAPATAC2_SPECTRAL(
        spectral_tasks.join(objects, by: 'dataset')
            .join(selected.map { s -> record(upstream: s.id, selected: s.selected) }, by: 'upstream')
            .map { t -> record(id: t.id, meta: record(engine: t.engine, nnz: t.nnz), adata: t.adata,
                               selected: t.selected, snapatac2_spectral_args: t.args, output_prefix: t.id) }
    )

    outputs = lsi.map { o -> record(task: o.id, key: 'X_lsi', embedding: o.embedding, summary: o.summary) }
        .mix(spectral.map { o -> record(task: o.id, key: 'X_spectral', embedding: o.embedding, summary: o.summary) })
    embeddings = runs.filter { r -> r.route in ['atac:lsi', 'atac:spectral'] }
        .map { r -> record(task: taskId(r, r.steps.last()), id: r.id, run: r.run, dataset: r.dataset,
                           modality: r.modality, route: r.route) }
        .join(outputs, by: 'task')
        .map { e -> record(id: e.id, run: e.run, dataset: e.dataset, modality: e.modality, route: e.route,
                           task: e.task, key: e.key, embedding: e.embedding, summary: e.summary) }

    emit:
    embeddings: Channel<Embedding> = embeddings
}

def taskId(run: Run, step: String) -> String {
    return "${run.dataset}.${run.tasks[step]}"
}
