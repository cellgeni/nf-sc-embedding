nextflow.enable.types = true

include { SCANPY_UMAP } from '../../../modules/cellgeni/scanpy/umap'
include { SCANPY_PLOTEMBEDDING } from '../../../modules/cellgeni/scanpy/plotembedding'
include { Neighbors; Umap; Plots } from '../../../workflows/types'
include { umapArgs } from '../../../workflows/routes'

/*
 * VISUALISE: a UMAP of every embedding, drawn from its kNN graph (once per embedding task: runs that share one share
 * its UMAP), then the figures of each dataset: one per run and colour, and one comparison per colour. Colours: --plot_color_by, or else
 * the batch column (when the dataset has two or more batches) and the label column. Each embedding carries its
 * dataset's run count, so a dataset's figures start as soon as its own UMAPs are done.
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/developers/flow.md
 *
 *   STEP 1   SCANPY_UMAP           once per embedding task, from its graph: a slim object with obsm['X_umap']
 *   STEP 2   back to runs          each run picks up its embedding task's UMAP
 *   STEP 3   gather per dataset    a dataset's UMAPs, as soon as all of its runs have one
 *   STEP 4   SCANPY_PLOTEMBEDDING  once per dataset: the PNG figures
 *
 * Running example: examples/samplesheet.csv with examples/runs.yml and --scib, on the pooled dataset atlas.gex,
 * where 5 runs have 4 PCA tasks, so 4 UMAP tasks and one figure task:
 *
 *   run           embedding task    UMAP task
 *   pca           atlas.gex.pca-01  atlas.gex.pca-01.umap
 *   pca_grid-01   atlas.gex.pca-02  atlas.gex.pca-02.umap
 *   pca_grid-02   atlas.gex.pca-03  atlas.gex.pca-03.umap
 *   pca_grid-03   atlas.gex.pca-04  atlas.gex.pca-04.umap
 *   pca_grid-04   atlas.gex.pca-01  atlas.gex.pca-01.umap   the same embedding as pca, so the same UMAP
 */
workflow VISUALISE {
    take:
    graphs: Channel<Neighbors>         // 36: each run's embedding and its kNN graph, e.g. atlas.gex.pca_grid-01; none
                                       // without --umap
    umap_params: Map<String, String>   // [umap_min_dist: '0.5', seed: '4', umap_engine: 'gpu']
    plot_color_by: String?             // null: --plot_color_by, the obs columns and genes to colour by
    batch_key: String                  // 'sample': coloured by when the dataset has two or more batches
    label_key: String                  // 'celltype': coloured by when --plot_color_by is not given
    plot_args: String                  // "--dpi 150 --counts-key 'X'"

    main:
    // STEP 1: SCANPY_UMAP, once per embedding task
    // umaps: record(id, meta, umap, summary), 4 on atlas.gex, e.g. atlas.gex.pca-02.umap (atlas.gex.pca-02.umap.umap.h5ad).
    // Runs that share an embedding task give the same record: unique keeps one.
    umaps = SCANPY_UMAP(
        graphs.map { g -> record(id: "${g.embedding_task}.umap", embedding: g.embedding, key: g.key, graph: g.graph) }
            .unique()
            .map { t -> record(id: t.id, meta: record(engine: umap_params['umap_engine']), embedding: t.embedding,
                               embedding_key: t.key, neighbors: t.graph, scanpy_umap_args: umapArgs(umap_params),
                               output_prefix: t.id) }
    )

    // STEP 2: back to runs
    // run_umaps: Umap, 36, e.g. atlas.gex.pca_grid-01: each run with its embedding task's UMAP, joined by UMAP task
    // id (many runs to one task)
    run_umaps = graphs
        .map { g -> record(task: "${g.embedding_task}.umap", id: g.id, run: g.run, dataset: g.dataset, dir: g.dir,
                           key: g.key, adata: g.adata, n_runs: g.n_runs) }
        .join(umaps.map { u -> record(task: u.id, umap: u.umap, summary: u.summary) }, by: 'task')
        .map { u -> record(id: u.id, run: u.run, dataset: u.dataset, dir: u.dir, key: u.key, task: u.task,
                           umap: u.umap, summary: u.summary, params: umap_params, adata: u.adata, n_runs: u.n_runs) }

    // STEP 3: gather per dataset
    // per_dataset: record(dataset, dir, adata, nnz, n_batches, umaps, names), 9, e.g. atlas.gex with 5 UMAPs. groupBy
    // emits a dataset as soon as its n_runs UMAPs are in; they are sorted by run name.
    per_dataset = graphs
        .map { g -> record(id: g.id, nnz: g.nnz, n_batches: g.n_batches) }
        .join(run_umaps, by: 'id')
        .map { u -> tuple(u.dataset, u.n_runs, u) }
        .groupBy()
        .map { group ->
            def sorted = group[1].toSorted { u -> u.run }
            record(dataset: "${group[0]}", dir: sorted[0].dir, adata: sorted[0].adata, nnz: sorted[0].nnz,
                   n_batches: sorted[0].n_batches, umaps: sorted.collect { u -> u.umap }.toList(),
                   names: sorted.collect { u -> u.run }.toList())
        }

    // STEP 4: SCANPY_PLOTEMBEDDING, once per dataset
    // plotted: record(id, meta, plots), 9, e.g. atlas.gex ([sample.png, celltype.png, sample/pca.png,
    // celltype/pca.png, ...])
    plotted = SCANPY_PLOTEMBEDDING(
        per_dataset.map { p ->
            def colours = plot_color_by ?: [p.n_batches > 1 ? batch_key : null, label_key].findAll { c -> c }.join(',')
            record(id: p.dataset, meta: record(nnz: p.nnz), adata: p.adata, umaps: p.umaps, names: p.names,
                   scanpy_plotembedding_args: (colours ? "--color '${colours}' " : '') + plot_args,
                   output_prefix: p.dataset)
        }
    )

    emit:
    // umaps: Umap, 36, e.g. atlas.gex.pca_grid-01; plots: Plots, 9, e.g. atlas.gex: each figure set back on its
    // dataset's record (for its folder), joined by id
    umaps: Channel<Umap> = run_umaps
    plots: Channel<Plots> = per_dataset.map { p -> record(id: p.dataset, dir: p.dir) }
        .join(plotted, by: 'id')
        .map { p -> record(id: p.id, dataset: p.id, dir: p.dir, plots: p.plots) }
}
