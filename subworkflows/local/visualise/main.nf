nextflow.enable.types = true

include { SCANPY_UMAP } from '../../../modules/cellgeni/scanpy/umap'
include { SCANPY_PLOTEMBEDDING } from '../../../modules/cellgeni/scanpy/plotembedding'
include { Dataset; Embedding; RunCount; Umap; Plots } from '../../../workflows/types'

/*
 * A UMAP of every embedding (once per embedding task: runs that share one share its UMAP), then the figures of each
 * dataset: one per run and colour, and one comparison per colour. Colours: --plot_color_by, or else the batch column
 * (when the dataset has two or more batches) and the label column. `sizes` gives each dataset's number of runs, so
 * a dataset's figures start as soon as its own UMAPs are done.
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/flow.md
 *
 * Overview
 *   inputs   embeddings  one per run and dataset (Embedding), from EMBED_RNA and EMBED_ATAC; none without --plot
 *            datasets    one per dataset (Dataset): the counts object whose obs columns colour the cells
 *            sizes       one per dataset (RunCount): how many runs, so how many UMAPs, the dataset has
 *            values      umap_args, umap_engine, plot_color_by, batch_key, label_key, plot_args
 *   STEP 1   SCANPY_UMAP           once per embedding task: a slim object with obsm['X_umap']
 *   STEP 2   back to runs          each run picks up its embedding task's UMAP
 *   STEP 3   gather per dataset    a dataset's UMAPs, as soon as all of its runs have one
 *   STEP 4   SCANPY_PLOTEMBEDDING  once per dataset: the PNG figures
 *   outputs  umaps  one per run and dataset (Umap)
 *            plots  one per dataset (Plots)
 *
 * Example values below: examples/samplesheet.csv with examples/runs.yml, on the pooled dataset atlas.rna, where 5
 * runs have 4 PCA tasks, so 4 UMAP tasks and one figure task:
 *
 *   run          embedding task    UMAP task
 *   pca          atlas.rna.pca-01  atlas.rna.pca-01.umap
 *   pca_grid-01  atlas.rna.pca-02  atlas.rna.pca-02.umap
 *   pca_grid-02  atlas.rna.pca-01  atlas.rna.pca-01.umap   the same embedding as pca, so the same UMAP
 *   pca_grid-03  atlas.rna.pca-03  atlas.rna.pca-03.umap
 *   pca_grid-04  atlas.rna.pca-04  atlas.rna.pca-04.umap
 */
workflow VISUALISE {
    take:
    // embeddings: one per run and dataset (5 on atlas.rna), from EMBED_RNA and EMBED_ATAC. SC_EMBEDDING passes none
    // when --plot is false.
    //   field      type    what it is                          example
    //   id         String  <dataset>.<run>                     'atlas.rna.pca_grid-01'
    //   run        String  the run's name                      'pca_grid-01'
    //   dataset    String  the dataset's id                    'atlas.rna'
    //   modality   String                                      'rna'
    //   route      String                                      'rna:pca'
    //   task       String  the task that computed it           'atlas.rna.pca-02'
    //   key        String  its obsm key in the embedding file  'X_pca'
    //   embedding  Path    the slim object                     atlas.rna.pca-02.pca.h5ad
    //   summary    Path    the embedding step's summary        atlas.rna.pca-02.pca.json
    embeddings: Channel<Embedding>
    // datasets: one per dataset, from DATASETS. VISUALISE reads four of its fields:
    //   field      type     what it is                                     example
    //   id         String   <name>.<modality>                              'atlas.rna'
    //   adata      Path     the counts object, whose obs columns (and      atlas.rna.h5ad
    //                       genes) colour the figures
    //   n_batches  Integer  values of the batch column: the batch column   3
    //                       is a colour only with two or more
    //   nnz        Long     stored values in the count matrix: sizes the figure task's memory (conf/modules.config)
    //   (name, modality, samples, produced, n_obs, summary: not used here)
    datasets: Channel<Dataset>
    // sizes: one per dataset, from SC_EMBEDDING: how many runs, so how many UMAPs, to wait for
    //   field    type     example
    //   dataset  String   'atlas.rna'
    //   n_runs   Integer  5
    sizes: Channel<RunCount>
    // Values, the same for every item:
    //   umap_args    String   '--n-neighbors 15 --min-dist 0.5 --seed 0' (--umap_n_neighbors, --umap_min_dist, --seed)
    //   umap_engine  String   'gpu': cpu or gpu, resolved from --umap_engine or --engine (auto picks gpu)
    //   plot_color_by  String?  null: --plot_color_by, comma-separated obs columns or genes that replace the default
    //                           colours
    //   batch_key    String   'sample': --batch_key
    //   label_key    String?  'celltype': --label_key
    //   plot_args    String   "--dpi 150 --counts-key 'X'" (--plot_dpi, --rna_counts_key)
    umap_args: String
    umap_engine: String
    plot_color_by: String?
    batch_key: String
    label_key: String?
    plot_args: String

    main:
    // STEP 1: SCANPY_UMAP, once per embedding task
    //
    // umap_tasks: one per embedding task (5 runs -> 4 UMAP tasks on atlas.rna)
    //   map     one UMAP task record per run:
    //     field      type    from              example
    //     id         String  "${e.task}.umap"  'atlas.rna.pca-02.umap'
    //     embedding  Path    e.embedding       atlas.rna.pca-02.pca.h5ad
    //     key        String  e.key             'X_pca'
    //   unique  runs that share an embedding task give identical records: keep one (pca and pca_grid-02 both give
    //           atlas.rna.pca-01.umap)
    umap_tasks = embeddings
        .map { e -> record(id: "${e.task}.umap", embedding: e.embedding, key: e.key) }
        .unique()
    // SCANPY_UMAP input: one per UMAP task
    //   map  into the module's input record:
    //     field             type     from                         example
    //     id                String   t.id                         'atlas.rna.pca-02.umap'
    //     meta              Record?  record(engine: umap_engine)  [engine: gpu]: what the task depends on (hashed)
    //     embedding         Path     t.embedding                  atlas.rna.pca-02.pca.h5ad
    //     embedding_key     String?  t.key                        'X_pca': the obsm entry to read
    //     scanpy_umap_args  String?  umap_args                    '--n-neighbors 15 --min-dist 0.5 --seed 0'
    //     output_prefix     String?  t.id                         names the output files
    // umaps (SCANPY_UMAP output): one per UMAP task
    //   field    type     example
    //   id       String   'atlas.rna.pca-02.umap'
    //   meta     Record?  as given
    //   umap     Path     atlas.rna.pca-02.umap.umap.h5ad: cell names and obsm['X_umap']
    //   summary  Path     atlas.rna.pca-02.umap.umap.json
    umaps = SCANPY_UMAP(
        umap_tasks.map { t -> record(id: t.id, meta: record(engine: umap_engine), embedding: t.embedding,
                                     embedding_key: t.key, scanpy_umap_args: umap_args, output_prefix: t.id) }
    )

    // STEP 2: back to one item per run (4 UMAP tasks -> 5 UMAPs on atlas.rna)
    //
    // run_umaps: one per run and dataset
    //   map   each run with its UMAP task's id: record(umap_task: "${e.task}.umap", id, run, dataset)
    //   join  add the UMAP file, with the output's id renamed `umap_task`, matching `umap_task` (many runs to one
    //         task: pca and pca_grid-02 both get atlas.rna.pca-01.umap's file)
    //   map   into a Umap, leaving out umap_task:
    //     field    type    from       example
    //     id       String  u.id       'atlas.rna.pca_grid-01'
    //     run      String  u.run      'pca_grid-01'
    //     dataset  String  u.dataset  'atlas.rna'
    //     umap     Path    u.umap     atlas.rna.pca-02.umap.umap.h5ad
    run_umaps = embeddings
        .map { e -> record(umap_task: "${e.task}.umap", id: e.id, run: e.run, dataset: e.dataset) }
        .join(umaps.map { u -> record(umap_task: u.id, umap: u.umap) }, by: 'umap_task')
        .map { u -> record(id: u.id, run: u.run, dataset: u.dataset, umap: u.umap) }

    // STEP 3: one item per dataset, as soon as all of its runs have a UMAP (5 UMAPs -> 1 on atlas.rna)
    //
    // One figure task per dataset, once all its UMAPs are done; runs in name order. groupBy emits a dataset as soon
    // as it has the number of items given in the tuple's middle (without it, only when the channel ends)
    //   join     add the dataset's n_runs from sizes, matching `dataset` (many runs to one dataset)
    //   map      tuple(dataset, n_runs, record): the group key, the group size and the item
    //   groupBy  collects the items by group key, and emits [dataset, Bag of records] when a group has n_runs items
    //            (5 on atlas.rna): a dataset's figures never wait for another dataset's UMAPs
    //   map      sort the dataset's records by run name, and keep two lists in that order:
    //     field    type          from                   example
    //     dataset  String        group[0]               'atlas.rna'
    //     umaps    List<Path>    each record's umap     [atlas.rna.pca-01.umap.umap.h5ad,
    //                                                    atlas.rna.pca-02.umap.umap.h5ad, ... 5 files]
    //     names    List<String>  each record's run      ['pca', 'pca_grid-01', 'pca_grid-02', 'pca_grid-03',
    //                                                    'pca_grid-04']
    per_dataset = run_umaps.join(sizes, by: 'dataset')
        .map { u -> tuple(u.dataset, u.n_runs, u) }
        .groupBy()
        .map { group ->
            def sorted = group[1].toSorted { u -> u.run }
            record(dataset: "${group[0]}", umaps: sorted.collect { u -> u.umap }.toList(),
                   names: sorted.collect { u -> u.run }.toList())
        }

    // STEP 4: SCANPY_PLOTEMBEDDING, once per dataset
    //
    // plot_inputs: one per dataset
    //   map   on datasets: record(dataset: d.id, adata, n_batches, nnz), the dataset's id renamed `dataset`
    //   join  add them to the dataset's UMAPs, matching `dataset` (one to one):
    //         record(dataset, umaps, names, adata, n_batches, nnz)
    plot_inputs = per_dataset.join(
        datasets.map { d -> record(dataset: d.id, adata: d.adata, n_batches: d.n_batches, nnz: d.nnz) }, by: 'dataset'
    )
    // SCANPY_PLOTEMBEDDING input: one per dataset
    //   map  work out the colours, then the module's input record. colours: --plot_color_by when given; else the batch
    //        column when the dataset has two or more batches, and the label column when there is one, comma-separated.
    //        atlas.rna (3 batches): 'sample,celltype'; S1.rna (1 batch): 'celltype'; neither: no --color, one plain
    //        UMAP per run
    //     field                      type          from                            example
    //     id                         String        p.dataset                       'atlas.rna'
    //     meta                       Record?       record(nnz: p.nnz)              what the task depends on (hashed)
    //     adata                      Path          p.adata                         atlas.rna.h5ad
    //     umaps                      List<Path>    p.umaps                         the 5 UMAP files, by run name
    //     names                      List<String>  p.names                         ['pca', 'pca_grid-01', ...]
    //     scanpy_plotembedding_args  String?       "--color '${colours}' "         "--color 'sample,celltype' --dpi
    //                                              + plot_args                      150 --counts-key 'X'"
    //     output_prefix              String?       p.dataset
    // plotted (SCANPY_PLOTEMBEDDING output): one per dataset
    //   field  type       example
    //   id     String     'atlas.rna'
    //   meta   Record?    as given
    //   plots  Set<Path>  plots/<run>.<colour>.png for every run and colour, and plots/compare.<colour>.png with a
    //                     panel per run: 12 on atlas.rna (pca.sample.png, pca.celltype.png, ..., compare.celltype.png)
    plotted = SCANPY_PLOTEMBEDDING(
        plot_inputs.map { p ->
            def colours = plot_color_by ?: [p.n_batches > 1 ? batch_key : null, label_key].findAll { c -> c }.join(',')
            record(id: p.dataset, meta: record(nnz: p.nnz), adata: p.adata, umaps: p.umaps, names: p.names,
                   scanpy_plotembedding_args: (colours ? "--color '${colours}' " : '') + plot_args,
                   output_prefix: p.dataset)
        }
    )

    emit:
    // umaps: one per run and dataset (5 on atlas.rna): run_umaps as it is. Runs that share an embedding task share
    // its UMAP file.
    //   field    type    what it is            example
    //   id       String  <dataset>.<run>       'atlas.rna.pca_grid-01'
    //   run      String  the run's name        'pca_grid-01'
    //   dataset  String  the dataset's id      'atlas.rna'
    //   umap     Path    the slim UMAP object  atlas.rna.pca-02.umap.umap.h5ad
    umaps: Channel<Umap> = run_umaps
    // plots: one per dataset (1 on atlas.rna): plotted, with its id also named `dataset`
    //   field    type       what it is        example
    //   id       String     the dataset's id  'atlas.rna'
    //   dataset  String     the same, p.id    'atlas.rna'
    //   plots    Set<Path>  the figures       12 PNG files on atlas.rna
    plots: Channel<Plots> = plotted.map { p -> record(id: p.id, dataset: p.id, plots: p.plots) }
}
