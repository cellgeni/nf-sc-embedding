nextflow.enable.types = true

include { SCANPY_UMAP } from '../../../modules/cellgeni/scanpy/umap'
include { RAPIDSSINGLECELL_UMAP } from '../../../modules/cellgeni/rapidssinglecell/umap'
include { SCANPY_PLOTEMBEDDING } from '../../../modules/cellgeni/scanpy/plotembedding'
include { Neighbors; Umap; Plots } from '../../../workflows/types'
include { umapArgs } from '../../../workflows/routes'

/*
 * VISUALISE: a UMAP of every embedding, drawn from its kNN graph (once per embedding task: runs that share one share
 * its UMAP), then the figures of each unit (a folder: a dataset, or the two datasets of a shared folder): one per run
 * and colour, and one comparison per colour. Colours: --plot_color_by, or else the batch column (when the unit has two
 * or more batches) and the label column, from the unit's gex object when it has one (a shared folder's ATAC panels
 * too: the two objects hold the same cells). Each embedding carries its unit's run count, so a unit's figures start as
 * soon as its own UMAPs are done.
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/developers/flow.md
 *
 *   STEP 1   SCANPY_UMAP           once per embedding task, from its graph: a slim object with obsm['X_umap'];
 *                                  RAPIDSSINGLECELL_UMAP instead when umap_engine is gpu
 *   STEP 2   back to runs          each run picks up its embedding task's UMAP
 *   STEP 3   gather per unit       a unit's UMAPs, as soon as all of its runs have one
 *   STEP 4   SCANPY_PLOTEMBEDDING  once per unit: the PNG figures
 *
 * Running example: examples/samplesheet.csv with examples/runs.yml, --multiome_mode all and --scib, on the pooled
 * dataset atlas.gex, where 5 runs have 4 PCA tasks, so 4 UMAP tasks and one figure task:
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
    graphs: Channel<Neighbors>         // 55: each run's embedding and its kNN graph, e.g. atlas.gex.pca_grid-01; none
                                       // without --umap
    umap_params: Map<String, String>   // [umap_min_dist: '0.5', seed: '4', umap_engine: 'gpu']
    plot_color_by: String?             // null: --plot_color_by, the obs columns and genes to colour by
    batch_key: String                  // 'sample': coloured by when the dataset has two or more batches
    label_key: String                  // 'celltype': coloured by when --plot_color_by is not given
    plot_args: String                  // "--dpi 150 --counts-key 'X'"

    main:
    // STEP 1: SCANPY_UMAP or RAPIDSSINGLECELL_UMAP, once per embedding task, by umap_engine
    // tasks: record(id, embedding, key, graph), 4 on atlas.gex, e.g. atlas.gex.pca-02.umap. Runs that share an
    // embedding task give the same record: unique keeps one.
    tasks = graphs.map { g -> record(id: "${g.embedding_task}.umap", embedding: g.embedding, key: g.key, graph: g.graph) }
        .unique()
    def engine = umap_params['umap_engine']
    // umaps: record(id, umap, summary), 4 on atlas.gex, e.g. atlas.gex.pca-02.umap (atlas.gex.pca-02.umap.umap.h5ad),
    // from the GPU module with --engine auto
    umaps_cpu = SCANPY_UMAP(
        tasks.filter { _t -> engine != 'gpu' }
            .map { t -> record(id: t.id, embedding: t.embedding, embedding_key: t.key, neighbors: t.graph,
                               scanpy_umap_args: umapArgs(umap_params), output_prefix: t.id) }
    )
    umaps_gpu = RAPIDSSINGLECELL_UMAP(
        tasks.filter { _t -> engine == 'gpu' }
            .map { t -> record(id: t.id, embedding: t.embedding, embedding_key: t.key, neighbors: t.graph,
                               rapidssinglecell_umap_args: umapArgs(umap_params), output_prefix: t.id) }
    )
    umaps = umaps_cpu.mix(umaps_gpu)

    // STEP 2: back to runs
    // run_umaps: Umap, 36, e.g. atlas.gex.pca_grid-01: each run with its embedding task's UMAP, joined by UMAP task
    // id (many runs to one task)
    run_umaps = graphs
        .map { g -> record(task: "${g.embedding_task}.umap", id: g.id, run: g.run, dataset: g.dataset, unit: g.unit,
                           modality: g.modality, dir: g.dir, key: g.key, adata: g.adata, nnz: g.nnz,
                           n_batches: g.n_batches, n_runs: g.n_runs) }
        .join(umaps.map { u -> record(task: u.id, umap: u.umap, summary: u.summary) }, by: 'task')
        .map { u -> record(id: u.id, run: u.run, dataset: u.dataset, unit: u.unit, modality: u.modality, dir: u.dir,
                           key: u.key, task: u.task, umap: u.umap, summary: u.summary, params: umap_params,
                           adata: u.adata, nnz: u.nnz, n_batches: u.n_batches, n_runs: u.n_runs) }

    // STEP 3: gather per unit
    // per_unit: record(unit, dir, adata, nnz, n_batches, umaps, names), 12, e.g. atlas.shared with 7 UMAPs (5 gex, 2
    // atac). groupBy emits a unit as soon as its n_runs UMAPs are in; they are sorted by run name. The colours come
    // from its gex object when it has one.
    per_unit = run_umaps
        .map { u -> tuple(u.unit, u.n_runs, u) }
        .groupBy()
        .map { group ->
            def sorted = group[1].toSorted { u -> u.run }
            def colours = sorted.find { u -> u.modality == 'gex' } ?: sorted[0]
            record(unit: "${group[0]}", dir: colours.dir, adata: colours.adata, nnz: colours.nnz,
                   n_batches: colours.n_batches, umaps: sorted.collect { u -> u.umap }.toList(),
                   names: sorted.collect { u -> u.run }.toList())
        }

    // STEP 4: SCANPY_PLOTEMBEDDING, once per unit
    // plotted: record(id, plots), 12, e.g. atlas.shared ([sample.png, celltype.png, sample/pca.png,
    // sample/lsi.png, celltype/pca.png, ...])
    plotted = SCANPY_PLOTEMBEDDING(
        per_unit.map { p ->
            def colours = plot_color_by ?: [p.n_batches > 1 ? batch_key : null, label_key].findAll { c -> c }.join(',')
            record(id: p.unit, nnz: p.nnz, adata: p.adata, umaps: p.umaps, names: p.names,
                   scanpy_plotembedding_args: (colours ? "--color '${colours}' " : '') + plot_args,
                   output_prefix: p.unit)
        }
    )

    emit:
    // umaps: Umap, 55, e.g. atlas.gex.pca_grid-01; plots: Plots, 12, e.g. atlas.shared: each figure set back on its
    // unit's record (for its folder), joined by id
    umaps: Channel<Umap> = run_umaps
    plots: Channel<Plots> = per_unit.map { p -> record(id: p.unit, dir: p.dir) }
        .join(plotted, by: 'id')
        .map { p -> record(id: p.id, dataset: p.id, dir: p.dir, plots: p.plots) }
}
