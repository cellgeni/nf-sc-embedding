nextflow.enable.types = true

include { SCANPY_UMAP } from '../../../modules/cellgeni/scanpy/umap'
include { RAPIDSSINGLECELL_UMAP } from '../../../modules/cellgeni/rapidssinglecell/umap'
include { OPENTSNE_TSNE } from '../../../modules/cellgeni/opentsne/tsne'
include { CUML_TSNE } from '../../../modules/cellgeni/cuml/tsne'
include { SCANPY_PLOTEMBEDDING } from '../../../modules/cellgeni/scanpy/plotembedding'
include { Neighbors; Lowdim; Plots } from '../../../workflows/types'
include { umapArgs; tsneArgs } from '../../../workflows/routes'

/*
 * VISUALISE: the low-dimensional visualisations --lowdim asks for, of every embedding: a UMAP drawn from its kNN graph
 * and a t-SNE of the embedding itself, each once per embedding task (runs that share one share them); then the figures
 * of each unit (a folder: a dataset, or the two datasets of a shared folder) on each method's coordinates, one per run
 * and colour and one comparison per colour. Colours: --plot_color_by, or else the batch column (when the unit has two
 * or more batches) and the label column, from the unit's gex object when it has one (a shared folder's ATAC panels
 * too: the two objects hold the same cells). A unit's figures on the cells' coordinates (spatial_args) come with its
 * first method's figures. Each embedding carries its unit's run count, so a unit's figures on one method start as soon
 * as its own coordinates of that method are done.
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/developers/flow.md
 *
 *   STEP 1   SCANPY_UMAP           once per embedding task, from its graph: a slim object with obsm['X_umap'];
 *                                  RAPIDSSINGLECELL_UMAP instead when umap_engine is gpu
 *            OPENTSNE_TSNE         once per embedding task, from its embedding: a slim object with obsm['X_tsne'];
 *                                  CUML_TSNE instead when tsne_engine is gpu
 *   STEP 2   back to runs          each run picks up its embedding task's coordinates of each method
 *   STEP 3   gather per unit       a unit's coordinates of one method, as soon as all of its runs have them
 *   STEP 4   SCANPY_PLOTEMBEDDING  once per unit and method: the PNG figures
 *
 * Running example: examples/samplesheet.csv with examples/runs.yml, --multiome_mode all and --scib, on the pooled
 * dataset atlas.gex, where 5 runs have 4 PCA tasks, so 4 UMAP tasks, 4 t-SNE tasks and two figure tasks:
 *
 *   run           embedding task    UMAP task              t-SNE task
 *   pca           atlas.gex.pca-01  atlas.gex.pca-01.umap  atlas.gex.pca-01.tsne
 *   pca_grid-01   atlas.gex.pca-02  atlas.gex.pca-02.umap  atlas.gex.pca-02.tsne
 *   pca_grid-02   atlas.gex.pca-03  atlas.gex.pca-03.umap  atlas.gex.pca-03.tsne
 *   pca_grid-03   atlas.gex.pca-04  atlas.gex.pca-04.umap  atlas.gex.pca-04.tsne
 *   pca_grid-04   atlas.gex.pca-01  atlas.gex.pca-01.umap  atlas.gex.pca-01.tsne   the same embedding as pca
 */
workflow VISUALISE {
    take:
    graphs: Channel<Neighbors>         // 55: each run's embedding and its kNN graph, e.g. atlas.gex.pca_grid-01; none
                                       // with --lowdim none
    methods: List<String>              // [umap, tsne]: --lowdim, in its order
    umap_params: Map<String, String>   // [umap_min_dist: '0.5', seed: '4', umap_engine: 'gpu']
    tsne_params: Map<String, String>   // [seed: '4', tsne_engine: 'gpu', tsne_perplexity: '30.0']
    plot_color_by: String?             // null: --plot_color_by, the obs columns and genes to colour by
    batch_key: String                  // 'sample': coloured by when the dataset has two or more batches
    label_key: String                  // 'celltype': coloured by when --plot_color_by is not given
    plot_args: String                  // "--dpi 150 --counts-key 'X'"
    spatial_args: String               // "--spatial-key 'spatial' --slice-key 'sample'": the first method's figures'

    main:
    // STEP 1: SCANPY_UMAP or RAPIDSSINGLECELL_UMAP, once per embedding task, by umap_engine
    // umap_tasks: record(id, embedding, key, graph), 4 on atlas.gex, e.g. atlas.gex.pca-02.umap; none without umap in
    // --lowdim. Runs that share an embedding task give the same record: unique keeps one.
    umap_tasks = graphs.filter { _g -> 'umap' in methods }
        .map { g -> record(id: "${g.embedding_task}.umap", embedding: g.embedding, key: g.key, graph: g.graph) }
        .unique()
    def umap_engine = umap_params['umap_engine']
    // umaps: record(task, coords, summary), 4 on atlas.gex, e.g. atlas.gex.pca-02.umap
    // (atlas.gex.pca-02.umap.umap.h5ad), from the GPU module with --engine auto
    umaps = SCANPY_UMAP(
        umap_tasks.filter { _t -> umap_engine != 'gpu' }
            .map { t -> record(id: t.id, embedding: t.embedding, embedding_key: t.key, neighbors: t.graph,
                               scanpy_umap_args: umapArgs(umap_params), output_prefix: t.id) }
    ).mix(RAPIDSSINGLECELL_UMAP(
        umap_tasks.filter { _t -> umap_engine == 'gpu' }
            .map { t -> record(id: t.id, embedding: t.embedding, embedding_key: t.key, neighbors: t.graph,
                               rapidssinglecell_umap_args: umapArgs(umap_params), output_prefix: t.id) }
    )).map { u -> record(task: u.id, coords: u.umap, summary: u.summary) }

    // OPENTSNE_TSNE or CUML_TSNE, once per embedding task, by tsne_engine
    // tsne_tasks: record(id, embedding, key), 4 on atlas.gex, e.g. atlas.gex.pca-02.tsne; none without tsne in --lowdim
    tsne_tasks = graphs.filter { _g -> 'tsne' in methods }
        .map { g -> record(id: "${g.embedding_task}.tsne", embedding: g.embedding, key: g.key) }
        .unique()
    def tsne_engine = tsne_params['tsne_engine']
    // tsnes: record(task, coords, summary), 4 on atlas.gex, e.g. atlas.gex.pca-02.tsne
    // (atlas.gex.pca-02.tsne.tsne.h5ad), from the GPU module with --engine auto
    tsnes = OPENTSNE_TSNE(
        tsne_tasks.filter { _t -> tsne_engine != 'gpu' }
            .map { t -> record(id: t.id, embedding: t.embedding, embedding_key: t.key,
                               opentsne_tsne_args: tsneArgs(tsne_params), output_prefix: t.id) }
    ).mix(CUML_TSNE(
        tsne_tasks.filter { _t -> tsne_engine == 'gpu' }
            .map { t -> record(id: t.id, embedding: t.embedding, embedding_key: t.key,
                               cuml_tsne_args: tsneArgs(tsne_params), output_prefix: t.id) }
    )).map { t -> record(task: t.id, coords: t.tsne, summary: t.summary) }

    // STEP 2: back to runs
    // run_coords: Lowdim, 10 on atlas.gex, e.g. atlas.gex.pca_grid-01.tsne: each run with each method's coordinates
    // of its embedding task, joined by task id (many runs to one task)
    run_coords = graphs
        .flatMap { g ->
            methods.collect { m ->
                record(task: "${g.embedding_task}.${m}", id: "${g.id}.${m}", run: g.run, method: m, dataset: g.dataset,
                       unit: g.unit, modality: g.modality, dir: g.dir, key: g.key, adata: g.adata, nnz: g.nnz,
                       n_batches: g.n_batches, n_runs: g.n_runs)
            }.toList()
        }
        .join(umaps.mix(tsnes), by: 'task')
        .map { u -> record(id: u.id, run: u.run, method: u.method, dataset: u.dataset, unit: u.unit,
                           modality: u.modality, dir: u.dir, key: u.key, task: u.task, coords: u.coords,
                           summary: u.summary, params: u.method == 'umap' ? umap_params : tsne_params, adata: u.adata,
                           nnz: u.nnz, n_batches: u.n_batches, n_runs: u.n_runs) }

    // STEP 3: gather per unit and method
    // per_unit: record(id, unit, method, dir, adata, nnz, n_batches, coords, names), 24, e.g. atlas.shared.tsne with 7
    // t-SNEs (5 gex, 2 atac). groupBy emits a unit's method as soon as its n_runs coordinates are in; they are sorted by
    // run name. The colours come from its gex object when it has one.
    per_unit = run_coords
        .map { u -> tuple(u.unit + '.' + u.method, u.n_runs, u) }
        .groupBy()
        .map { group ->
            def sorted = group[1].toSorted { u -> u.run }
            def colours = sorted.find { u -> u.modality == 'gex' } ?: sorted[0]
            record(id: "${group[0]}", unit: colours.unit, method: colours.method, dir: colours.dir,
                   adata: colours.adata, nnz: colours.nnz, n_batches: colours.n_batches,
                   coords: sorted.collect { u -> u.coords }.toList(), names: sorted.collect { u -> u.run }.toList())
        }

    // STEP 4: SCANPY_PLOTEMBEDDING, once per unit and method
    // plotted: record(id, plots), 24, e.g. atlas.shared.tsne ([tsne/sample.png, tsne/celltype.png,
    // tsne/sample/pca.png, tsne/sample/lsi.png, ...], under plots/)
    plotted = SCANPY_PLOTEMBEDDING(
        per_unit.map { p ->
            def colours = plot_color_by ?: [p.n_batches > 1 ? batch_key : null, label_key].findAll { c -> c }.join(',')
            record(id: p.id, nnz: p.nnz, adata: p.adata, coords: p.coords, names: p.names, basis: p.method,
                   scanpy_plotembedding_args: (colours ? "--color '${colours}' " : '') + plot_args +
                       (p.method == methods[0] ? " ${spatial_args}" : ''),
                   output_prefix: p.id)
        }
    )

    emit:
    // lowdims: Lowdim, 110, e.g. atlas.gex.pca_grid-01.tsne; plots: Plots, 24, e.g. atlas.shared.tsne: each figure set
    // back on its unit's record (for its folder), joined by id
    lowdims: Channel<Lowdim> = run_coords
    plots: Channel<Plots> = per_unit.map { p -> record(id: p.id, unit: p.unit, method: p.method, dir: p.dir) }
        .join(plotted, by: 'id')
        .map { p -> record(id: p.id, dataset: p.unit, method: p.method, dir: p.dir, plots: p.plots) }
}
