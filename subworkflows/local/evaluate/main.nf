nextflow.enable.types = true

include { SCIBMETRICS_BENCHMARK } from '../../../modules/cellgeni/scibmetrics/benchmark'
include { SCIBMETRICS_COLLECT } from '../../../modules/cellgeni/scibmetrics/collect'
include { Dataset; Embedding; RunCount; Scores; ScoreTable } from '../../../workflows/types'

/*
 * scib-metrics for datasets with two or more batches: every run is scored against the dataset's batch and label
 * columns, with the dataset's baseline run (`baselines`: modality -> run name, an unintegrated embedding) for
 * pcr_comparison, then one table per dataset. Datasets with a single batch get no scores: batch correction has no
 * meaning there.
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/flow.md
 *
 * Overview
 *   inputs   embeddings  one per run and dataset (Embedding), from EMBED_RNA and EMBED_ATAC; none without --scib
 *            datasets    one per dataset (Dataset): the counts object, whose obs holds the batch and label columns
 *            sizes       one per dataset (RunCount): how many runs, so how many scores, the dataset has
 *            values      baselines, benchmark_args, scib_engine
 *   STEP 1   what each run is scored with: its dataset's object and its dataset's baseline embedding
 *   STEP 2   SCIBMETRICS_BENCHMARK  once per run on a dataset with two or more batches: the run's scores
 *   STEP 3   gather per dataset     a dataset's scores, as soon as all of its runs are scored
 *   STEP 4   SCIBMETRICS_COLLECT    once per such dataset: one table and its figure
 *   outputs  scores  one per scored run (Scores)
 *            tables  one per scored dataset (ScoreTable)
 *
 * Example values below: examples/samplesheet.csv with examples/runs.yml, run with --scib. Only
 * atlas.rna (3 batches) and atlas.atac (2 batches) have two or more batches. On atlas.rna, 5 runs give 5 scoring
 * tasks, one per run (so pca and pca_grid-02, which share the PCA task pca-01, are scored separately), and one
 * table. The baseline of every RNA dataset is the run pca_baseline, which --scib adds and which shares pca's tasks
 * (baselines [rna: 'pca_baseline', atac: 'lsi_baseline']).
 */
workflow EVALUATE {
    take:
    // embeddings: one per run and dataset (5 on atlas.rna), from EMBED_RNA and EMBED_ATAC. SC_EMBEDDING passes none
    // when --scib is false.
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
    // datasets: one per dataset, from DATASETS. EVALUATE reads three of its fields:
    //   field      type     what it is                                     example
    //   id         String   <name>.<modality>                              'atlas.rna'
    //   adata      Path     the counts object: only its obs is read        atlas.rna.h5ad
    //                       (batch and label columns)
    //   n_batches  Integer  values of the batch column: scored only with   3
    //                       two or more
    //   (name, modality, samples, produced, n_obs, nnz, summary: not used here)
    datasets: Channel<Dataset>
    // sizes: one per dataset, from SC_EMBEDDING: how many runs, so how many scores, to wait for
    //   field    type     example
    //   dataset  String   'atlas.rna'
    //   n_runs   Integer  5
    sizes: Channel<RunCount>
    // Values, the same for every item:
    //   baselines       Map<String, String>  [rna: 'pca_baseline', atac: 'lsi_baseline']: modality -> the run whose
    //                                        embedding is the unintegrated baseline (baselineRuns, workflows/routes.nf)
    //   benchmark_args  String               "--batch-key 'sample' --label-key 'celltype' --fraction 1.0 --seed 4"
    //                                        (--batch_key, --label_key, --scib_fraction, --seed)
    //   scib_engine     String               'gpu': cpu or gpu, resolved from --scib_engine or --engine (auto: gpu)
    baselines: Map<String, String>
    benchmark_args: String
    scib_engine: String

    main:
    // STEP 1: what each run is scored with
    //
    // eligible: one per dataset with two or more batches (atlas.rna and atlas.atac; S1.rna and the others have 1)
    //   filter  keep the datasets with n_batches > 1
    //   map     keep the object, and name the dataset's id `dataset`, the key the runs are joined on:
    //     field    type    from     example
    //     dataset  String  d.id     'atlas.rna'
    //     adata    Path    d.adata  atlas.rna.h5ad
    eligible = datasets.filter { d -> d.n_batches > 1 }.map { d -> record(dataset: d.id, adata: d.adata) }
    // baseline: one per dataset (5 embeddings -> 1 on atlas.rna): the embedding of its modality's baseline run
    //   filter  keep the embeddings whose run is baselines[modality]: pca_baseline on RNA datasets, lsi_baseline on
    //           ATAC ones
    //   map
    //     field         type    from         example
    //     dataset       String  e.dataset    'atlas.rna'
    //     baseline      Path    e.embedding  atlas.rna.pca-01.pca.h5ad: the run pca_baseline's embedding (pca's task)
    //     baseline_key  String  e.key        'X_pca'
    baseline = embeddings.filter { e -> e.run == baselines[e.modality] }
        .map { e -> record(dataset: e.dataset, baseline: e.embedding, baseline_key: e.key) }
    // inputs: one per run on an eligible dataset (5 on atlas.rna, none on S1.rna)
    //   join  add the dataset's adata from eligible, matching `dataset` (many runs to one dataset). A run whose
    //         dataset is not eligible finds no match and is dropped
    //   join  add the dataset's baseline, matching `dataset` (many runs to one baseline):
    //         record(id, run, dataset, modality, route, task, key, embedding, summary, adata, baseline, baseline_key)
    inputs = embeddings.join(eligible, by: 'dataset').join(baseline, by: 'dataset')

    // STEP 2: SCIBMETRICS_BENCHMARK, once per run on an eligible dataset
    //
    // SCIBMETRICS_BENCHMARK input: one per run (5 on atlas.rna)
    //   map  into the module's input record:
    //     field                       type     from                         example
    //     id                          String   i.id                         'atlas.rna.pca_grid-01'
    //     meta                        Record?  record(engine: scib_engine)  [engine: gpu]: what the task depends on
    //     adata                       Path     i.adata                      atlas.rna.h5ad
    //     embedding                   Path     i.embedding                  atlas.rna.pca-02.pca.h5ad
    //     embedding_key               String?  i.key                        'X_pca'
    //     baseline                    Path?    i.baseline                   atlas.rna.pca-01.pca.h5ad
    //     baseline_key                String?  i.baseline_key               'X_pca'
    //     name                        String   i.run                        'pca_grid-01': the run in the scores
    //     scibmetrics_benchmark_args  String?  benchmark_args               "--batch-key 'sample' --label-key ..."
    //     output_prefix               String?  i.id                         names the output files
    // scored (SCIBMETRICS_BENCHMARK output): one per run
    //   field    type     example
    //   id       String   'atlas.rna.pca_grid-01'
    //   meta     Record?  as given
    //   scores   Path     atlas.rna.pca_grid-01.scib.csv: one row per metric (run, metric, type, value)
    //   summary  Path     atlas.rna.pca_grid-01.scib.json: the cells scored (and their digest), timings, jax backend
    scored = SCIBMETRICS_BENCHMARK(
        inputs.map { i -> record(id: i.id, meta: record(engine: scib_engine), adata: i.adata, embedding: i.embedding,
                                 embedding_key: i.key, baseline: i.baseline, baseline_key: i.baseline_key,
                                 name: i.run, scibmetrics_benchmark_args: benchmark_args, output_prefix: i.id) }
    )
    // run_scores: one per scored run (5 on atlas.rna)
    //   map   the run's own fields: record(id, run, dataset)
    //   join  add its scores, matching `id` (one to one)
    //   map
    //     field    type    from       example
    //     id       String  s.id       'atlas.rna.pca_grid-01'
    //     run      String  s.run      'pca_grid-01'
    //     dataset  String  s.dataset  'atlas.rna'
    //     scores   Path    s.scores   atlas.rna.pca_grid-01.scib.csv
    //     summary  Path    s.summary  atlas.rna.pca_grid-01.scib.json
    run_scores = inputs.map { i -> record(id: i.id, run: i.run, dataset: i.dataset) }
        .join(scored, by: 'id')
        .map { s -> record(id: s.id, run: s.run, dataset: s.dataset, scores: s.scores, summary: s.summary) }

    // STEP 3: one item per dataset, as soon as all of its runs are scored (5 scores -> 1 on atlas.rna)
    //
    // One table per dataset, as soon as all of its runs are scored (groupBy takes the group size in the middle)
    //   join     add the dataset's n_runs from sizes, matching `dataset` (many runs to one dataset)
    //   map      tuple(dataset, n_runs, record): the group key, the group size and the item
    //   groupBy  collects the items by group key, and emits [dataset, Bag of records] when a group has n_runs items
    //            (5 on atlas.rna): a dataset's table never waits for another dataset's scores. Every run of an
    //            eligible dataset is scored, so n_runs is also the number of scores
    //   map      sort the dataset's records by id, and keep two lists in that order:
    //     field      type        from                   example
    //     id         String      group[0]               'atlas.rna'
    //     scores     List<Path>  each record's scores   [atlas.rna.pca.scib.csv, atlas.rna.pca_grid-01.scib.csv, ...]
    //     summaries  List<Path>  each record's summary  [atlas.rna.pca.scib.json, ...]
    per_dataset = run_scores.join(sizes, by: 'dataset')
        .map { s -> tuple(s.dataset, s.n_runs, s) }
        .groupBy()
        .map { group ->
            def sorted = group[1].toSorted { s -> s.id }
            record(id: "${group[0]}", scores: sorted.collect { s -> s.scores }.toList(),
                   summaries: sorted.collect { s -> s.summary }.toList())
        }

    // STEP 4: SCIBMETRICS_COLLECT, once per eligible dataset
    //
    // SCIBMETRICS_COLLECT input: one per dataset
    //   map  into the module's input record:
    //     field                     type        from         example
    //     id                        String      p.id         'atlas.rna'
    //     meta                      Record?     null         the task depends on nothing else
    //     scores                    List<Path>  p.scores     the 5 score files, by run id
    //     summaries                 List<Path>  p.summaries  the 5 summaries, in the same order
    //     scibmetrics_collect_args  String?     null
    //     output_prefix             String?     p.id         names the output files
    // tables (SCIBMETRICS_COLLECT output): one per dataset
    //   field   type     example
    //   id      String   'atlas.rna'
    //   meta    Record?  as given
    //   table   Path     atlas.rna.scib.csv: one row per run, one column per metric, and the aggregates
    //   figure  Path     atlas.rna.scib.svg: the same table drawn
    tables = SCIBMETRICS_COLLECT(
        per_dataset.map { p -> record(id: p.id, meta: null, scores: p.scores, summaries: p.summaries,
                                      scibmetrics_collect_args: null, output_prefix: p.id) }
    )

    emit:
    // scores: one per scored run (5 on atlas.rna): run_scores without the summary
    //   field    type    what it is                 example
    //   id       String  <dataset>.<run>            'atlas.rna.pca_grid-01'
    //   run      String  the run's name             'pca_grid-01'
    //   dataset  String  the dataset's id           'atlas.rna'
    //   scores   Path    the run's scib-metrics     atlas.rna.pca_grid-01.scib.csv
    scores: Channel<Scores> = run_scores.map { s -> record(id: s.id, run: s.run, dataset: s.dataset, scores: s.scores) }
    // tables: one per scored dataset (1 on atlas.rna): the COLLECT output, with its id also named `dataset`
    //   field    type    what it is              example
    //   id       String  the dataset's id        'atlas.rna'
    //   dataset  String  the same, t.id          'atlas.rna'
    //   table    Path    every run's scores      atlas.rna.scib.csv
    //   figure   Path    the table as a figure   atlas.rna.scib.svg
    tables: Channel<ScoreTable> = tables.map { t -> record(id: t.id, dataset: t.id, table: t.table, figure: t.figure) }
}
