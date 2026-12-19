nextflow.enable.types = true

include { SCIBMETRICS_BENCHMARK } from '../../../modules/cellgeni/scibmetrics/benchmark'
include { SCIBMETRICS_COLLECT } from '../../../modules/cellgeni/scibmetrics/collect'
include { ANNDATA_KNNAGREEMENT } from '../../../modules/cellgeni/anndata/knnagreement'
include { Embedding; Neighbors; Scores; ScoreTable } from '../../../workflows/types'

/*
 * EVALUATE: scib-metrics on datasets with two or more batches, or with cell labels. Every embedding task is scored
 * once against its dataset's batch and label columns, on the cells with a label (on every cell, with the label-free
 * metrics, when none has one), with the dataset's baseline (an unintegrated embedding, which --scib adds as a
 * reference and never as a run) for pcr_comparison; a dataset with one batch gets the bio-conservation metrics only,
 * and no baseline (batch correction has no meaning there). Each run gets its task's scores; then one table per unit
 * (a folder), with a row per run. Every unit with two or more runs also gets the agreement of their kNN graphs, which
 * needs neither labels nor batches. A shared folder's table holds the runs of both modalities, each scored on
 * its own modality's object against that modality's baseline (the two objects hold the same cells, in one order, as
 * the table's same-cells check needs).
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/developers/flow.md
 *
 *   STEP 1   SCIBMETRICS_BENCHMARK  once per embedding task on a dataset with two or more batches, or with labels
 *   STEP 2   back to runs           each run picks up its embedding task's scores
 *   STEP 3   gather per unit        a unit's scores, as soon as all of its runs have them
 *   STEP 4   SCIBMETRICS_COLLECT    once per unit: one table and its figure
 *   STEP 5   ANNDATA_KNNAGREEMENT   once per unit with two or more runs: the kNN agreement of each pair of runs
 *
 * Running example: examples/samplesheet.csv with examples/runs.yml, --multiome_mode all and --scib. atlas.gex (3
 * batches), atlas.atac (2) and the shared cells of atlas (2: S3 has no ATAC) get every metric; the other datasets
 * have one batch each and their cells have no labels, so they are not scored. On atlas.gex, 5 runs have 4 PCA tasks,
 * so 4 scoring tasks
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
    embeddings: Channel<Embedding>  // 55: one per run and dataset, e.g. atlas.gex.pca_grid-01; none without --scib
    references: Channel<Embedding>  // 4: the baseline of each dataset with two or more batches (none with one), e.g.
                                    // atlas.gex.pca_baseline (baselineRuns, workflows/routes.nf)
    benchmark_args: String          // "--batch-key 'sample' --label-key 'celltype' --fraction 1.0 --seed 4"
    scib_engine: String             // 'gpu': cpu or gpu, from --scib_engine or --engine (auto: gpu)
    graphs: Channel<Neighbors>      // 55: the runs' kNN graphs, e.g. atlas.gex.pca_grid-01; none without --scib

    main:
    // eligible: Embedding, 14, e.g. atlas.gex.pca_grid-01: the runs on datasets with two or more batches (atlas.gex's
    // 5, atlas.atac's lsi and spectral, and the same 7 on atlas's shared cells), or with labels (none here)
    eligible = embeddings.filter { e -> e.n_batches > 1 || e.n_labels > 0 }
    // baseline: record(dataset, baseline, baseline_key), 4, e.g. atlas.gex (atlas.gex.pca-01.pca.h5ad, X_pca): the
    // embedding of the dataset's baseline
    baseline = references.map { e -> record(dataset: e.dataset, baseline: e.embedding, baseline_key: e.key) }

    // STEP 1: SCIBMETRICS_BENCHMARK, once per embedding task
    // scored: record(id, scores, summary), 4 on atlas.gex, e.g. atlas.gex.pca-02.scib
    // (atlas.gex.pca-02.scib.scib.csv, with the task id in its run column). Each run's embedding on a dataset with two
    // or more batches is joined to its dataset's baseline (many runs to one); one with one batch has none. Runs that
    // share a task then give the same record: unique keeps one.
    batched = eligible.filter { e -> e.n_batches > 1 }.join(baseline, by: 'dataset')
        .map { e -> record(id: "${e.task}.scib", adata: e.adata, embedding: e.embedding, key: e.key,
                           baseline: e.baseline, baseline_key: e.baseline_key, name: e.task) }
    unbatched = eligible.filter { e -> e.n_batches < 2 }
        .map { e -> record(id: "${e.task}.scib", adata: e.adata, embedding: e.embedding, key: e.key,
                           baseline: null, baseline_key: null, name: e.task) }
    scored = SCIBMETRICS_BENCHMARK(
        batched.mix(unbatched)
            .unique()
            .map { t -> record(id: t.id, engine: scib_engine, adata: t.adata, embedding: t.embedding,
                               embedding_key: t.key, baseline: t.baseline, baseline_key: t.baseline_key,
                               name: t.name, scibmetrics_benchmark_args: benchmark_args, output_prefix: t.id) }
    )

    // STEP 2: back to runs
    // run_scores: record(id, run, dataset, unit, dir, n_runs, scores, summary), 14, e.g. atlas.gex.pca_grid-01: each
    // run with its embedding task's scores, joined by scoring task id (many runs to one task)
    run_scores = eligible
        .map { e -> record(score_task: "${e.task}.scib", id: e.id, run: e.run, dataset: e.dataset, unit: e.unit,
                           dir: e.dir, n_runs: e.n_runs) }
        .join(scored.map { s -> record(score_task: s.id, scores: s.scores, summary: s.summary) }, by: 'score_task')

    // STEP 3: gather per unit
    // per_unit: record(id, dir, scores, summaries, names), 3, e.g. atlas.shared with 7 runs (5 gex, 2 atac). Every run
    // of an eligible unit has scores (a shared folder's two datasets have the same cells, so the same batches), so
    // groupBy emits a unit as soon as its n_runs are in; they are sorted by run name, and a task's files appear once
    // per run that shares it.
    per_unit = run_scores
        .map { s -> tuple(s.unit, s.n_runs, s) }
        .groupBy()
        .map { group ->
            def sorted = group[1].toSorted { s -> s.run }
            record(id: "${group[0]}", dir: sorted[0].dir, scores: sorted.collect { s -> s.scores }.toList(),
                   summaries: sorted.collect { s -> s.summary }.toList(), names: sorted.collect { s -> s.run }.toList())
        }

    // STEP 4: SCIBMETRICS_COLLECT, once per unit
    // tables: record(id, table, figure), 3, e.g. atlas.shared (atlas.shared.scib.csv: a row per run, named by
    // `names`; atlas.shared.scib.svg)
    tables = SCIBMETRICS_COLLECT(
        per_unit.map { p -> record(id: p.id, scores: p.scores, summaries: p.summaries, names: p.names,
                                      scibmetrics_collect_args: null, output_prefix: p.id) }
    )

    // STEP 5: ANNDATA_KNNAGREEMENT, once per unit with two or more runs
    // agreed: record(id, table, figure, summary), 12, e.g. atlas.shared (atlas.shared.knn_agreement.csv: 7 x 7
    // runs). groupBy emits a unit as soon as its n_runs graphs are in; they are sorted by run name.
    agreed = ANNDATA_KNNAGREEMENT(
        graphs.filter { g -> g.n_runs > 1 }
            .map { g -> tuple(g.unit, g.n_runs, g) }
            .groupBy()
            .map { group ->
                def sorted = group[1].toSorted { g -> g.run }
                record(id: "${group[0]}", graphs: sorted.collect { g -> g.graph }.toList(),
                       names: sorted.collect { g -> g.run }.toList(), anndata_knnagreement_args: null,
                       output_prefix: "${group[0]}")
            }
    )
    // agreement_dirs: record(id, dir), one per unit with two or more runs, e.g. atlas.shared (atlas)
    agreement_dirs = graphs.filter { g -> g.n_runs > 1 }.map { g -> record(id: g.unit, dir: g.dir) }.unique()

    emit:
    // scores: Scores, 14, e.g. atlas.gex.pca_grid-01; tables: ScoreTable, 3, e.g. atlas.shared: each table back on its
    // unit's record (for its folder), joined by id
    scores: Channel<Scores> = run_scores
        .map { s -> record(id: s.id, run: s.run, dataset: s.dataset, unit: s.unit, dir: s.dir, scores: s.scores) }
    tables: Channel<ScoreTable> = per_unit.map { p -> record(id: p.id, dir: p.dir) }
        .join(tables, by: 'id')
        .map { t -> record(id: t.id, dataset: t.id, dir: t.dir, table: t.table, figure: t.figure) }
    // agreements: ScoreTable, 12, e.g. atlas.shared: each agreement table back on its unit's folder, joined by id
    agreements: Channel<ScoreTable> = agreement_dirs.join(agreed, by: 'id')
        .map { a -> record(id: a.id, dataset: a.id, dir: a.dir, table: a.table, figure: a.figure) }
}
