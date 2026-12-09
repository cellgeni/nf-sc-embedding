nextflow.enable.types = true

include { SCANPY_UMAP } from '../../../modules/cellgeni/scanpy/umap'
include { SCANPY_PLOTEMBEDDING } from '../../../modules/cellgeni/scanpy/plotembedding'
include { Dataset; Embedding; RunCount; Umap; Plots } from '../../../workflows/types'

/*
 * A UMAP of every embedding (once per embedding task: runs that share one share its UMAP), then the figures of each
 * dataset: one per run and colour, and one comparison per colour. Colours: --plot_color, or else the batch column
 * (when the dataset has two or more batches) and the label column. `sizes` gives each dataset's number of runs, so
 * a dataset's figures start as soon as its own UMAPs are done.
 */
workflow VISUALISE {
    take:
    embeddings: Channel<Embedding>
    datasets: Channel<Dataset>
    sizes: Channel<RunCount>
    umap_args: String
    umap_engine: String
    plot_color: String?
    batch_key: String
    label_key: String?
    plot_args: String

    main:
    umap_tasks = embeddings
        .map { e -> record(id: "${e.task}.umap", embedding: e.embedding, key: e.key) }
        .unique()
    umaps = SCANPY_UMAP(
        umap_tasks.map { t -> record(id: t.id, meta: record(engine: umap_engine), embedding: t.embedding,
                                     embedding_key: t.key, scanpy_umap_args: umap_args, output_prefix: t.id) }
    )
    run_umaps = embeddings
        .map { e -> record(umap_task: "${e.task}.umap", id: e.id, run: e.run, dataset: e.dataset) }
        .join(umaps.map { u -> record(umap_task: u.id, umap: u.umap) }, by: 'umap_task')
        .map { u -> record(id: u.id, run: u.run, dataset: u.dataset, umap: u.umap) }

    // One figure task per dataset, once all its UMAPs are done; runs in name order. groupBy emits a dataset as soon
    // as it has the number of items given in the tuple's middle (without it, only when the channel ends)
    per_dataset = run_umaps.join(sizes, by: 'dataset')
        .map { u -> tuple(u.dataset, u.n_runs, u) }
        .groupBy()
        .map { group ->
            def sorted = group[1].toSorted { u -> u.run }
            record(dataset: "${group[0]}", umaps: sorted.collect { u -> u.umap }.toList(),
                   names: sorted.collect { u -> u.run }.toList())
        }
    plot_inputs = per_dataset.join(
        datasets.map { d -> record(dataset: d.id, adata: d.adata, n_batches: d.n_batches, nnz: d.nnz) }, by: 'dataset'
    )
    plotted = SCANPY_PLOTEMBEDDING(
        plot_inputs.map { p ->
            def colours = plot_color ?: [p.n_batches > 1 ? batch_key : null, label_key].findAll { c -> c }.join(',')
            record(id: p.dataset, meta: record(nnz: p.nnz), adata: p.adata, umaps: p.umaps, names: p.names,
                   scanpy_plotembedding_args: (colours ? "--color '${colours}' " : '') + plot_args,
                   output_prefix: p.dataset)
        }
    )

    emit:
    umaps: Channel<Umap> = run_umaps
    plots: Channel<Plots> = plotted.map { p -> record(id: p.id, dataset: p.id, plots: p.plots) }
}
