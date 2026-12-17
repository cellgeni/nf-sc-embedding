nextflow.enable.types = true

include { SCIBMETRICS_BENCHMARK } from '../../../modules/cellgeni/scibmetrics/benchmark'
include { SCIBMETRICS_COLLECT } from '../../../modules/cellgeni/scibmetrics/collect'
include { Embedding; Scores; ScoreTable } from '../../../workflows/types'

/*
 * EVALUATE: scib-metrics on datasets with two or more batches (with one, batch correction has no meaning). Every
 * embedding task is scored once against its dataset's batch and label columns, on the cells with a label (on every
 * cell, with the label-free metrics, when none has one), with the dataset's baseline (an unintegrated embedding, which
 * --scib adds as a reference and never as a run) for pcr_comparison; each run gets its task's scores; then one table
 * per dataset, with a row per run.
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/developers/flow.md
 *
 *   STEP 1   SCIBMETRICS_BENCHMARK  once per embedding task on a dataset with two or more batches
 *   STEP 2   back to runs           each run picks up its embedding task's scores
 *   STEP 3   gather per dataset     a dataset's scores, as soon as all of its runs have them
 *   STEP 4   SCIBMETRICS_COLLECT    once per dataset: one table and its figure
 *
 * Running example: examples/samplesheet.csv with examples/runs.yml and --scib. atlas.gex (3 batches) and atlas.atac
 * (2) are scored; the other datasets have one batch each. On atlas.gex, 5 runs have 4 PCA tasks, so 4 scoring tasks
 * and one table with 5 rows; atlas.atac's 2 runs (lsi, spectral) have 2. atlas.gex's baseline, pca_baseline, has
 * pca's parameters, so it is pca's embedding (atlas.gex.pca-01), computed once.
 *
 *   run           embedding task    scoring task
 *   pca           atlas.gex.pca-01  atlas.gex.pca-01.scib
 *   pca_grid-01   atlas.gex.pca-02  atlas.gex.pca-02.scib
 *   pca_grid-02   atlas.gex.pca-03  atlas.gex.pca-03.scib
 *   pca_grid-03   atlas.gex.pca-04  atlas.gex.pca-04.scib
 *   pca_grid-04   atlas.gex.pca-01  atlas.gex.pca-01.scib   the same embedding as pca, so the same scores
 */
workflow EVALUATE {
    take:
    embeddings: Channel<Embedding>  // 36: one per run and dataset, e.g. atlas.gex.pca_grid-01; none without --scib
    references: Channel<Embedding>  // 2: the baseline of each dataset with two or more batches, e.g.
                                    // atlas.gex.pca_baseline (baselineRuns, workflows/routes.nf)
    benchmark_args: String          // "--batch-key 'sample' --label-key 'celltype' --fraction 1.0 --seed 4"
    scib_engine: String             // 'gpu': cpu or gpu, from --scib_engine or --engine (auto: gpu)

    main:
    // eligible: Embedding, 7, e.g. atlas.gex.pca_grid-01: the runs on datasets with two or more batches (atlas.gex's
    // 5; atlas.atac's lsi and spectral)
    eligible = embeddings.filter { e -> e.n_batches > 1 }
    // baseline: record(dataset, baseline, baseline_key), 2, e.g. atlas.gex (atlas.gex.pca-01.pca.h5ad, X_pca): the
    // embedding of the dataset's baseline
    baseline = references.map { e -> record(dataset: e.dataset, baseline: e.embedding, baseline_key: e.key) }

    // STEP 1: SCIBMETRICS_BENCHMARK, once per embedding task
    // scored: record(id, meta, scores, summary), 4 on atlas.gex, e.g. atlas.gex.pca-02.scib
    // (atlas.gex.pca-02.scib.scib.csv, with the task id in its run column). Each run's embedding is joined to its
    // dataset's baseline (many runs to one); runs that share a task then give the same record: unique keeps one.
    scored = SCIBMETRICS_BENCHMARK(
        eligible.join(baseline, by: 'dataset')
            .map { e -> record(id: "${e.task}.scib", adata: e.adata, embedding: e.embedding, key: e.key,
                               baseline: e.baseline, baseline_key: e.baseline_key, name: e.task) }
            .unique()
            .map { t -> record(id: t.id, meta: record(engine: scib_engine), adata: t.adata, embedding: t.embedding,
                               embedding_key: t.key, baseline: t.baseline, baseline_key: t.baseline_key,
                               name: t.name, scibmetrics_benchmark_args: benchmark_args, output_prefix: t.id) }
    )

    // STEP 2: back to runs
    // run_scores: record(id, run, dataset, dir, n_runs, scores, summary), 7, e.g. atlas.gex.pca_grid-01: each run with
    // its embedding task's scores, joined by scoring task id (many runs to one task)
    run_scores = eligible
        .map { e -> record(score_task: "${e.task}.scib", id: e.id, run: e.run, dataset: e.dataset, dir: e.dir,
                           n_runs: e.n_runs) }
        .join(scored.map { s -> record(score_task: s.id, scores: s.scores, summary: s.summary) }, by: 'score_task')

    // STEP 3: gather per dataset
    // per_dataset: record(id, dir, scores, summaries, names), 2, e.g. atlas.gex with 5 runs. Every run of an eligible
    // dataset has scores, so groupBy emits a dataset as soon as its n_runs are in; they are sorted by run name, and
    // a task's files appear once per run that shares it.
    per_dataset = run_scores
        .map { s -> tuple(s.dataset, s.n_runs, s) }
        .groupBy()
        .map { group ->
            def sorted = group[1].toSorted { s -> s.run }
            record(id: "${group[0]}", dir: sorted[0].dir, scores: sorted.collect { s -> s.scores }.toList(),
                   summaries: sorted.collect { s -> s.summary }.toList(), names: sorted.collect { s -> s.run }.toList())
        }

    // STEP 4: SCIBMETRICS_COLLECT, once per dataset
    // tables: record(id, meta, table, figure), 2, e.g. atlas.gex (atlas.gex.scib.csv: a row per run, named by
    // `names`; atlas.gex.scib.svg)
    tables = SCIBMETRICS_COLLECT(
        per_dataset.map { p -> record(id: p.id, meta: null, scores: p.scores, summaries: p.summaries, names: p.names,
                                      scibmetrics_collect_args: null, output_prefix: p.id) }
    )

    emit:
    // scores: Scores, 7, e.g. atlas.gex.pca_grid-01; tables: ScoreTable, 2, e.g. atlas.gex: each table back on its
    // dataset's record (for its folder), joined by id
    scores: Channel<Scores> = run_scores
        .map { s -> record(id: s.id, run: s.run, dataset: s.dataset, dir: s.dir, scores: s.scores) }
    tables: Channel<ScoreTable> = per_dataset.map { p -> record(id: p.id, dir: p.dir) }
        .join(tables, by: 'id')
        .map { t -> record(id: t.id, dataset: t.id, dir: t.dir, table: t.table, figure: t.figure) }
}
