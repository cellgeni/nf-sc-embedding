nextflow.enable.types = true

include { SCANPY_PREPROCESS } from '../../../modules/cellgeni/scanpy/preprocess'
include { SCANPY_PCA } from '../../../modules/cellgeni/scanpy/pca'
include { Run; Dataset; Embedding } from '../../../workflows/types'
include { preprocessArgs; pcaArgs } from '../../../workflows/routes'

/*
 * EMBED_RNA: the RNA routes, from runs to embeddings.
 *   rna:pca  preprocess (normalise -> log1p -> HVG) -> PCA
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/flow.md
 *
 * Overview
 *   inputs   runs      one per run and RNA dataset (Run)
 *            datasets  one per RNA dataset (Dataset): the counts object each run starts from
 *   STEP 1   SCANPY_PREPROCESS  once per preprocess task: normalised, log1p, HVG-only object
 *   STEP 2   SCANPY_PCA         once per PCA task, on its preprocess task's object: a slim object with X_pca
 *   STEP 3   back to runs       each run picks up its PCA task's files
 *   output   embeddings         one per run and RNA dataset (Embedding)
 *
 * Runs share tasks. Two runs whose parameters agree on a step, and on every step before it, get the same task name
 * for that step (planned in workflows/routes.nf, `buildSpecs`). So steps 1 and 2 first turn the runs into tasks and
 * drop the duplicates, and step 3 hands each task's output to every run that named it.
 *
 * Example values below: examples/samplesheet.csv with examples/runs.yml, on the pooled dataset atlas.rna, where 5
 * runs need 2 preprocess tasks and 4 PCA tasks:
 *
 *   run          hvg_n_top_genes  pca_n_comps  preprocess task  PCA task
 *   pca          2000             50           preprocess-01    pca-01
 *   pca_grid-01  2000             30           preprocess-01    pca-02
 *   pca_grid-02  2000             50           preprocess-01    pca-01   the same values as pca, so the same tasks
 *   pca_grid-03  5000             30           preprocess-02    pca-03
 *   pca_grid-04  5000             50           preprocess-02    pca-04
 */
workflow EMBED_RNA {
    take:
    // runs: one per run and RNA dataset (5 on atlas.rna). SC_EMBEDDING makes one for every run spec that applies
    // to the dataset.
    //   field     type                 what it is                       example
    //   id        String               <dataset>.<run>                  'atlas.rna.pca_grid-01'
    //   run       String               the run's name                   'pca_grid-01'
    //   dataset   String               the dataset's id                 'atlas.rna'
    //   modality  String                                                'rna'
    //   route     String                                                'rna:pca'
    //   steps     List<String>         the route's steps, in order      ['preprocess', 'pca']
    //   tasks     Map<String, String>  step -> task name                [preprocess: 'preprocess-01', pca: 'pca-02']
    //   params    Map<String, String>  every parameter the route reads  [hvg_n_top_genes: '2000', pca_n_comps: '30',
    //                                  (defaults filled in, engines     preprocess_engine: 'cpu', ...]
    //                                  resolved), as strings
    runs: Channel<Run>
    // datasets: one per RNA dataset, from DATASETS.
    //   field      type          what it is                                      example
    //   id         String        <name>.<modality>                               'atlas.rna'
    //   name       String        the samplesheet's dataset name                  'atlas'
    //   modality   String                                                        'rna'
    //   samples    List<String>  the samples pooled in it                        ['S1', 'S2', 'S3']
    //   adata      Path          the counts object                               atlas.rna.h5ad
    //   produced   Boolean       written by the pipeline, or an input as it is   true
    //   n_obs      Integer       cells
    //   n_batches  Integer       values of the batch column                      3
    //   nnz        Long          stored values in the count matrix
    //   summary    Path          ANNDATA_INSPECT's summary                       atlas.rna.inspect.json
    datasets: Channel<Dataset>

    main:
    // objects: one per RNA dataset. What the steps that read the counts need from it.
    //   map  keep three fields, and name the dataset's id `dataset`, the key the tasks are joined on
    //   field    type    from      example
    //   dataset  String  d.id      'atlas.rna'
    //   adata    Path    d.adata   atlas.rna.h5ad
    //   nnz      Long    d.nnz     sizes the memory of the steps that load the counts (conf/modules.config)
    objects = datasets.map { d -> record(dataset: d.id, adata: d.adata, nnz: d.nnz) }

    // STEP 1: SCANPY_PREPROCESS, once per preprocess task
    //
    // prepare_tasks: one per preprocess task (5 runs -> 2 tasks on atlas.rna)
    //   filter  keep the runs whose route has a preprocess step (every rna:pca run does)
    //   map     one task record per run:
    //     field    type    from                              example
    //     id       String  taskId(r, 'preprocess')           'atlas.rna.preprocess-01'
    //     dataset  String  r.dataset                         'atlas.rna'
    //     args     String  preprocessArgs(r.params)          "--counts-key 'X' --target-sum 10000.0 --flavor seurat
    //                                                         --n-top-genes 2000"
    //     engine   String  r.params['preprocess_engine']     'cpu'
    //   unique  runs that share a task give identical records: keep one (pca, pca_grid-01 and pca_grid-02 all give
    //           atlas.rna.preprocess-01)
    prepare_tasks = runs.filter { r -> 'preprocess' in r.steps }
        .map { r -> record(id: taskId(r, 'preprocess'), dataset: r.dataset, args: preprocessArgs(r.params),
                           engine: r.params['preprocess_engine']) }
        .unique()
    // SCANPY_PREPROCESS input: one per preprocess task
    //   join  add the dataset's adata and nnz to each task, matching `dataset` (many tasks to one dataset):
    //         record(id, dataset, args, engine, adata, nnz)
    //   map   into the module's input record:
    //     field                   type     from                                   example
    //     id                      String   t.id                                   'atlas.rna.preprocess-01'
    //     meta                    Record?  record(engine: t.engine, nnz: t.nnz)   what the task depends on (hashed)
    //     adata                   Path     t.adata                                atlas.rna.h5ad
    //     scanpy_preprocess_args  String?  t.args
    //     output_prefix           String?  t.id                                   names the output files
    // prepared (SCANPY_PREPROCESS output): one per preprocess task
    //   field     type     example
    //   id        String   'atlas.rna.preprocess-01'
    //   meta      Record?  as given
    //   prepared  Path     atlas.rna.preprocess-01.preprocess.h5ad: HVGs only, X log-normalised, layers['counts']
    //   summary   Path     atlas.rna.preprocess-01.preprocess.json
    prepared = SCANPY_PREPROCESS(
        prepare_tasks.join(objects, by: 'dataset')
            .map { t -> record(id: t.id, meta: record(engine: t.engine, nnz: t.nnz), adata: t.adata,
                               scanpy_preprocess_args: t.args, output_prefix: t.id) }
    )

    // STEP 2: SCANPY_PCA, once per PCA task, on its preprocess task's object
    //
    // pca_tasks: one per PCA task (5 runs -> 4 tasks on atlas.rna)
    //   filter  keep the runs whose route has a PCA step
    //   map     one task record per run:
    //     field     type    from                       example
    //     id        String  taskId(r, 'pca')           'atlas.rna.pca-02'
    //     upstream  String  taskId(r, 'preprocess')    'atlas.rna.preprocess-01': the object PCA reads
    //     args      String  pcaArgs(r.params)          '--n-comps 30 --seed 0'
    //     engine    String  r.params['pca_engine']     'cpu'
    //   unique  runs that share a task give identical records: keep one (pca and pca_grid-02 both give
    //           atlas.rna.pca-01)
    pca_tasks = runs.filter { r -> 'pca' in r.steps }
        .map { r -> record(id: taskId(r, 'pca'), upstream: taskId(r, 'preprocess'), args: pcaArgs(r.params),
                           engine: r.params['pca_engine']) }
        .unique()
    // SCANPY_PCA input: one per PCA task
    //   map   prepared's id renamed `upstream`, the key to join on: record(upstream, prepared)
    //   join  add the preprocessed object to each PCA task, matching `upstream` (many PCA tasks to one
    //         preprocess task: pca-01 and pca-02 both read preprocess-01): record(id, upstream, args, engine,
    //         prepared)
    //   map   into the module's input record:
    //     field            type     from                        example
    //     id               String   t.id                        'atlas.rna.pca-02'
    //     meta             Record?  record(engine: t.engine)
    //     adata            Path     t.prepared                  atlas.rna.preprocess-01.preprocess.h5ad
    //     scanpy_pca_args  String?  t.args                      '--n-comps 30 --seed 0'
    //     output_prefix    String?  t.id
    // pca (SCANPY_PCA output): one per PCA task
    //   field      type     example
    //   id         String   'atlas.rna.pca-02'
    //   meta       Record?  as given
    //   embedding  Path     atlas.rna.pca-02.pca.h5ad: cell names, obsm['X_pca'], the genes with varm['PCs']
    //   summary    Path     atlas.rna.pca-02.pca.json
    pca = SCANPY_PCA(
        pca_tasks.join(prepared.map { p -> record(upstream: p.id, prepared: p.prepared) }, by: 'upstream')
            .map { t -> record(id: t.id, meta: record(engine: t.engine), adata: t.prepared, scanpy_pca_args: t.args,
                               output_prefix: t.id) }
    )

    // STEP 3: back to one item per run (4 PCA tasks -> 5 embeddings on atlas.rna)
    //
    // embeddings
    //   filter  keep the runs whose route ends with PCA (rna:pca)
    //   map     each run with its PCA task's id: record(task: taskId(r, 'pca'), id, run, dataset, modality, route)
    //   join    add the PCA output, whose id is renamed `task`, matching `task` (many runs to one task: pca and
    //           pca_grid-02 both get atlas.rna.pca-01's files)
    //   map     into an Embedding (below), adding key 'X_pca'
    embeddings = runs.filter { r -> r.route == 'rna:pca' }
        .map { r -> record(task: taskId(r, 'pca'), id: r.id, run: r.run, dataset: r.dataset, modality: r.modality,
                           route: r.route) }
        .join(pca.map { p -> record(task: p.id, embedding: p.embedding, summary: p.summary) }, by: 'task')
        .map { e -> record(id: e.id, run: e.run, dataset: e.dataset, modality: e.modality, route: e.route,
                           task: e.task, key: 'X_pca', embedding: e.embedding, summary: e.summary) }

    emit:
    // embeddings: one per run and RNA dataset, like `runs`. Runs that share a PCA task share its files.
    //   field      type    what it is                            example
    //   id         String  <dataset>.<run>, as in runs           'atlas.rna.pca_grid-01'
    //   run        String                                        'pca_grid-01'
    //   dataset    String                                        'atlas.rna'
    //   modality   String                                        'rna'
    //   route      String                                        'rna:pca'
    //   task       String  the PCA task that computed it         'atlas.rna.pca-02'
    //   key        String  its obsm key in the embedding file    'X_pca'
    //   embedding  Path    the slim object                       atlas.rna.pca-02.pca.h5ad
    //   summary    Path    the PCA summary                       atlas.rna.pca-02.pca.json
    embeddings: Channel<Embedding> = embeddings
}

// A run's task id for one step: its dataset's id, then the step's task name from the run's `tasks` map.
// Task names repeat across datasets (every dataset has a preprocess-01), so the dataset makes the id unique.
//   taskId(run, 'pca') on the run pca_grid-01 of atlas.rna  ->  'atlas.rna' + '.' + 'pca-02'  ->  'atlas.rna.pca-02'
def taskId(run: Run, step: String) -> String {
    return "${run.dataset}.${run.tasks[step]}"
}
