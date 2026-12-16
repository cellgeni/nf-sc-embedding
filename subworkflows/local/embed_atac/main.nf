nextflow.enable.types = true

include { ATAC_LSI } from '../../../modules/cellgeni/atac/lsi'
include { SNAPATAC2_SELECTFEATURES } from '../../../modules/cellgeni/snapatac2/selectfeatures'
include { SNAPATAC2_SPECTRAL } from '../../../modules/cellgeni/snapatac2/spectral'
include { Run; Dataset; Embedding } from '../../../workflows/types'
include { lsiArgs; selectArgs; spectralArgs } from '../../../workflows/routes'

/*
 * EMBED_ATAC: the ATAC routes, from runs to embeddings.
 *   atac:lsi       TF-IDF -> SVD (one module)
 *   atac:spectral  feature selection -> spectral embedding
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/flow.md
 *
 * Overview
 *   inputs   runs      one per run and ATAC dataset (Run)
 *            datasets  one per ATAC dataset (Dataset): the counts object each run starts from
 *   STEP 1   ATAC_LSI                  once per LSI task: a slim object with X_lsi
 *   STEP 2   SNAPATAC2_SELECTFEATURES  once per feature-selection task: a feature mask (var['selected'], no cells)
 *   STEP 3   SNAPATAC2_SPECTRAL        once per spectral task, on the counts and its feature-selection task's mask:
 *                                      a slim object with X_spectral
 *   STEP 4   back to runs              each run picks up the files of its route's last task
 *   output   embeddings                one per run and ATAC dataset (Embedding)
 *
 * Runs share tasks, as in EMBED_RNA. Two runs whose parameters agree on a step, and on every step before it, get the
 * same task name for that step (planned in workflows/routes.nf, `buildSpecs`). So steps 1 to 3 first turn the runs
 * into tasks and drop the duplicates, and step 4 hands each task's output to every run that named it. Two spectral
 * runs that differ only in spectral parameters, for example, share one feature selection.
 *
 * Example values below: examples/samplesheet.csv with examples/runs.yml, on the pooled dataset atlas.atac (samples
 * S1 and S2), where 2 runs need 1 task per step. The runs sheet limits spectral to atlas, so S1.atac and S2.atac get
 * lsi only.
 *
 *   run       route          step: task name                                     engine
 *   lsi       atac:lsi       lsi: lsi                                            gpu (--engine auto)
 *   spectral  atac:spectral  selectfeatures: selectfeatures, spectral: spectral  CPU only, gpu (from the runs sheet)
 *
 * Run names and task names are separate: here both runs are named after their route, and the planner names a step's
 * task after the step alone when the step has one setting, so the run atlas.atac.lsi and the task atlas.atac.lsi
 * read the same.
 */
workflow EMBED_ATAC {
    take:
    // runs: one per run and ATAC dataset (2 on atlas.atac). SC_EMBEDDING makes one for every run spec that applies
    // to the dataset.
    //   field     type                 what it is                       example
    //   id        String               <dataset>.<run>                  'atlas.atac.spectral'
    //   run       String               the run's name                   'spectral'
    //   dataset   String               the dataset's id                 'atlas.atac'
    //   modality  String                                                'atac'
    //   route     String                                                'atac:spectral'
    //   steps     List<String>         the route's steps, in order      ['selectfeatures', 'spectral']
    //   tasks     Map<String, String>  step -> task name                [selectfeatures: 'selectfeatures',
    //                                                                    spectral: 'spectral']
    //   params    Map<String, String>  every parameter the route reads  [select_n_features: '500000',
    //                                  (defaults filled in, engines     spectral_n_comps: '20',
    //                                  resolved), as strings            spectral_engine: 'gpu', ...]
    runs: Channel<Run>
    // datasets: one per ATAC dataset, from DATASETS.
    //   field      type          what it is                                      example
    //   id         String        <name>.<modality>                               'atlas.atac'
    //   name       String        the samplesheet's dataset name                  'atlas'
    //   modality   String                                                        'atac'
    //   samples    List<String>  the samples pooled in it                        ['S1', 'S2']
    //   adata      Path          the counts object                               atlas.atac.h5ad
    //   produced   Boolean       written by the pipeline, or an input as it is   true
    //   n_obs      Integer       cells
    //   n_batches  Integer       values of the batch column                      2
    //   nnz        Long          stored values in the count matrix
    //   summary    Path          ANNDATA_INSPECT's summary                       atlas.atac.inspect.json
    datasets: Channel<Dataset>

    main:
    // objects: one per ATAC dataset. What the steps that read the counts need from it.
    //   map  keep three fields, and name the dataset's id `dataset`, the key the tasks are joined on
    //   field    type    from      example
    //   dataset  String  d.id      'atlas.atac'
    //   adata    Path    d.adata   atlas.atac.h5ad
    //   nnz      Long    d.nnz     sizes the memory of the steps that load the counts (conf/modules.config)
    objects = datasets.map { d -> record(dataset: d.id, adata: d.adata, nnz: d.nnz) }

    // STEP 1: ATAC_LSI, once per LSI task (atac:lsi)
    //
    // lsi_tasks: one per LSI task (2 runs -> 1 task on atlas.atac)
    //   filter  keep the runs whose route has an LSI step (lsi; spectral has none): 1 run
    //   map     one task record per run:
    //     field    type    from                     example
    //     id       String  taskId(r, 'lsi')         'atlas.atac.lsi'
    //     dataset  String  r.dataset                'atlas.atac'
    //     args     String  lsiArgs(r.params)        "--counts-key 'X' --scale-factor 10000.0 --n-comps 50 --seed 0"
    //     engine   String  r.params['lsi_engine']   'gpu'
    //   unique  runs that share a task give identical records: keep one (none share here)
    lsi_tasks = runs.filter { r -> 'lsi' in r.steps }
        .map { r -> record(id: taskId(r, 'lsi'), dataset: r.dataset, args: lsiArgs(r.params),
                           engine: r.params['lsi_engine']) }
        .unique()
    // ATAC_LSI input: one per LSI task
    //   join  add the dataset's adata and nnz to each task, matching `dataset` (many tasks to one dataset):
    //         record(id, dataset, args, engine, adata, nnz)
    //   map   into the module's input record:
    //     field          type     from                                   example
    //     id             String   t.id                                   'atlas.atac.lsi'
    //     meta           Record?  record(engine: t.engine, nnz: t.nnz)   what the task depends on (hashed)
    //     adata          Path     t.adata                                atlas.atac.h5ad
    //     atac_lsi_args  String?  t.args
    //     output_prefix  String?  t.id                                   names the output files
    // lsi (ATAC_LSI output): one per LSI task
    //   field      type     example
    //   id         String   'atlas.atac.lsi'
    //   meta       Record?  as given
    //   embedding  Path     atlas.atac.lsi.lsi.h5ad: cell names, obsm['X_lsi'], uns['lsi']
    //   summary    Path     atlas.atac.lsi.lsi.json
    lsi = ATAC_LSI(
        lsi_tasks.join(objects, by: 'dataset')
            .map { t -> record(id: t.id, meta: record(engine: t.engine, nnz: t.nnz), adata: t.adata,
                               atac_lsi_args: t.args, output_prefix: t.id) }
    )

    // STEP 2: SNAPATAC2_SELECTFEATURES, once per feature-selection task (the first step of atac:spectral)
    //
    // select_tasks: one per feature-selection task (2 runs -> 1 task on atlas.atac)
    //   filter  keep the runs whose route has a selectfeatures step (spectral): 1 run
    //   map     one task record per run, without an engine (the step runs on CPU only):
    //     field    type    from                           example
    //     id       String  taskId(r, 'selectfeatures')    'atlas.atac.selectfeatures'
    //     dataset  String  r.dataset                      'atlas.atac'
    //     args     String  selectArgs(r.params)           "--counts-key 'X' --n-features 500000
    //                                                      --filter-lower-quantile 0.005 --filter-upper-quantile 0.005"
    //   unique  runs that share a task give identical records: keep one (none share here)
    select_tasks = runs.filter { r -> 'selectfeatures' in r.steps }
        .map { r -> record(id: taskId(r, 'selectfeatures'), dataset: r.dataset, args: selectArgs(r.params)) }
        .unique()
    // SNAPATAC2_SELECTFEATURES input: one per feature-selection task
    //   join  add the dataset's adata and nnz to each task, matching `dataset` (many tasks to one dataset):
    //         record(id, dataset, args, adata, nnz)
    //   map   into the module's input record:
    //     field                          type     from                example
    //     id                             String   t.id                'atlas.atac.selectfeatures'
    //     meta                           Record?  record(nnz: t.nnz)  memory only: no engine (hashed)
    //     adata                          Path     t.adata             atlas.atac.h5ad
    //     snapatac2_selectfeatures_args  String?  t.args
    //     output_prefix                  String?  t.id                names the output files
    // selected (SNAPATAC2_SELECTFEATURES output): one per feature-selection task
    //   field     type     example
    //   id        String   'atlas.atac.selectfeatures'
    //   meta      Record?  as given
    //   selected  Path     atlas.atac.selectfeatures.selectfeatures.h5ad: the feature mask, every feature of the
    //                      input with var['selected'], and no cells
    //   summary   Path     atlas.atac.selectfeatures.selectfeatures.json
    selected = SNAPATAC2_SELECTFEATURES(
        select_tasks.join(objects, by: 'dataset')
            .map { t -> record(id: t.id, meta: record(nnz: t.nnz), adata: t.adata,
                               snapatac2_selectfeatures_args: t.args, output_prefix: t.id) }
    )

    // STEP 3: SNAPATAC2_SPECTRAL, once per spectral task, on the counts and its feature-selection task's mask
    //
    // spectral_tasks: one per spectral task (2 runs -> 1 task on atlas.atac)
    //   filter  keep the runs whose route has a spectral step (spectral): 1 run
    //   map     one task record per run:
    //     field     type    from                           example
    //     id        String  taskId(r, 'spectral')          'atlas.atac.spectral'
    //     dataset   String  r.dataset                      'atlas.atac'
    //     upstream  String  taskId(r, 'selectfeatures')    'atlas.atac.selectfeatures': the mask spectral reads
    //     args      String  spectralArgs(r.params)         "--counts-key 'X' --n-comps 20 --distance-metric cosine
    //                                                      --seed 0"
    //     engine    String  r.params['spectral_engine']    'gpu'
    //   unique  runs that share a task give identical records: keep one (none share here)
    spectral_tasks = runs.filter { r -> 'spectral' in r.steps }
        .map { r -> record(id: taskId(r, 'spectral'), dataset: r.dataset, upstream: taskId(r, 'selectfeatures'),
                           args: spectralArgs(r.params), engine: r.params['spectral_engine']) }
        .unique()
    // SNAPATAC2_SPECTRAL input: one per spectral task
    //   join  add the dataset's adata and nnz to each task, matching `dataset` (many tasks to one dataset):
    //         record(id, dataset, upstream, args, engine, adata, nnz)
    //   map   on selected: its id renamed `upstream`, the key to join on: record(upstream, selected)
    //   join  add the feature mask to each task, matching `upstream` (many spectral tasks to one feature-selection
    //         task): record(id, dataset, upstream, args, engine, adata, nnz, selected)
    //   map   into the module's input record:
    //     field                    type     from                                  example
    //     id                       String   t.id                                  'atlas.atac.spectral'
    //     meta                     Record?  record(engine: t.engine, nnz: t.nnz)  what the task depends on (hashed)
    //     adata                    Path     t.adata                               atlas.atac.h5ad: the counts
    //     selected                 Path?    t.selected                            the mask: atlas.atac.selectfeatures
    //                                                                             .selectfeatures.h5ad
    //     snapatac2_spectral_args  String?  t.args
    //     output_prefix            String?  t.id                                  names the output files
    // spectral (SNAPATAC2_SPECTRAL output): one per spectral task
    //   field      type     example
    //   id         String   'atlas.atac.spectral'
    //   meta       Record?  as given
    //   embedding  Path     atlas.atac.spectral.spectral.h5ad: cell names, obsm['X_spectral'],
    //                       uns['spectral_eigenvalue']
    //   summary    Path     atlas.atac.spectral.spectral.json
    spectral = SNAPATAC2_SPECTRAL(
        spectral_tasks.join(objects, by: 'dataset')
            .join(selected.map { s -> record(upstream: s.id, selected: s.selected) }, by: 'upstream')
            .map { t -> record(id: t.id, meta: record(engine: t.engine, nnz: t.nnz), adata: t.adata,
                               selected: t.selected, snapatac2_spectral_args: t.args, output_prefix: t.id) }
    )

    // STEP 4: back to one item per run (2 tasks -> 2 embeddings on atlas.atac)
    //
    // outputs: one per task that ends a route (1 LSI + 1 spectral on atlas.atac); the feature masks are not here
    //   map  on lsi and on spectral: the output's id renamed `task`, the key to join on, with the obsm key its
    //        embedding is under:
    //     field      type    from                       example
    //     task       String  o.id                       'atlas.atac.spectral'
    //     key        String  'X_lsi' or 'X_spectral'    'X_spectral'
    //     embedding  Path    o.embedding                atlas.atac.spectral.spectral.h5ad
    //     summary    Path    o.summary                  atlas.atac.spectral.spectral.json
    //   mix  both into one channel (2 on atlas.atac)
    outputs = lsi.map { o -> record(task: o.id, key: 'X_lsi', embedding: o.embedding, summary: o.summary) }
        .mix(spectral.map { o -> record(task: o.id, key: 'X_spectral', embedding: o.embedding, summary: o.summary) })
    // embeddings
    //   filter  keep the runs whose route is atac:lsi or atac:spectral (both runs)
    //   map     each run with the id of its route's last task: record(task: taskId(r, r.steps.last()), id, run,
    //           dataset, modality, route); lsi -> 'atlas.atac.lsi', spectral -> 'atlas.atac.spectral'
    //   join    add the output, matching `task` (many runs to one task): its key, embedding and summary
    //   map     into an Embedding (below)
    embeddings = runs.filter { r -> r.route in ['atac:lsi', 'atac:spectral'] }
        .map { r -> record(task: taskId(r, r.steps.last()), id: r.id, run: r.run, dataset: r.dataset,
                           modality: r.modality, route: r.route) }
        .join(outputs, by: 'task')
        .map { e -> record(id: e.id, run: e.run, dataset: e.dataset, modality: e.modality, route: e.route,
                           task: e.task, key: e.key, embedding: e.embedding, summary: e.summary) }

    emit:
    // embeddings: one per run and ATAC dataset, like `runs`. Runs that share their last task share its files.
    //   field      type    what it is                                  example
    //   id         String  <dataset>.<run>, as in runs                 'atlas.atac.spectral'
    //   run        String                                              'spectral'
    //   dataset    String                                              'atlas.atac'
    //   modality   String                                              'atac'
    //   route      String                                              'atac:spectral'
    //   task       String  the task of the route's last step           'atlas.atac.spectral'
    //   key        String  its obsm key in the embedding file          'X_spectral' ('X_lsi' for atac:lsi)
    //   embedding  Path    the slim object                             atlas.atac.spectral.spectral.h5ad
    //   summary    Path    that task's summary                         atlas.atac.spectral.spectral.json
    embeddings: Channel<Embedding> = embeddings
}

// A run's task id for one step: its dataset's id, then the step's task name from the run's `tasks` map.
// Task names repeat across datasets (S1.atac, S2.atac and atlas.atac each have an lsi task), so the dataset makes the
// id unique.
//   taskId(run, 'selectfeatures') on the run spectral of atlas.atac
//     ->  'atlas.atac' + '.' + 'selectfeatures'  ->  'atlas.atac.selectfeatures'
def taskId(run: Run, step: String) -> String {
    return "${run.dataset}.${run.tasks[step]}"
}
