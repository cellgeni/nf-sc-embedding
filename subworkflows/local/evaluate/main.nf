nextflow.enable.types = true

include { SCIBMETRICS_BENCHMARK } from '../../../modules/cellgeni/scibmetrics/benchmark'
include { SCIBMETRICS_COLLECT } from '../../../modules/cellgeni/scibmetrics/collect'
include { Dataset; Embedding; Scores; ScoreTable } from '../../../workflows/types'

/*
 * scib-metrics for datasets with two or more batches: every run is scored against the dataset's batch and label
 * columns, with the dataset's baseline run (`baselines`: modality -> run name, an unintegrated embedding) for
 * pcr_comparison, then one table per dataset. Datasets with a single batch get no scores: batch correction has no
 * meaning there.
 */
workflow EVALUATE {
    take:
    embeddings: Channel<Embedding>
    datasets: Channel<Dataset>
    baselines: Map<String, String>
    benchmark_args: String
    scib_engine: String

    main:
    eligible = datasets.filter { d -> d.n_batches > 1 }.map { d -> record(dataset: d.id, adata: d.adata) }
    baseline = embeddings.filter { e -> e.run == baselines[e.modality] }
        .map { e -> record(dataset: e.dataset, baseline: e.embedding, baseline_key: e.key) }
    inputs = embeddings.join(eligible, by: 'dataset').join(baseline, by: 'dataset')
    scored = SCIBMETRICS_BENCHMARK(
        inputs.map { i -> record(id: i.id, meta: record(engine: scib_engine), adata: i.adata, embedding: i.embedding,
                                 embedding_key: i.key, baseline: i.baseline, baseline_key: i.baseline_key,
                                 name: i.run, scibmetrics_benchmark_args: benchmark_args, output_prefix: i.id) }
    )
    run_scores = inputs.map { i -> record(id: i.id, run: i.run, dataset: i.dataset) }
        .join(scored, by: 'id')
        .map { s -> record(id: s.id, run: s.run, dataset: s.dataset, scores: s.scores, summary: s.summary) }

    per_dataset = run_scores.collect().flatMap { all ->
        all.groupBy { s -> s.dataset }.entrySet().collect { e ->
            def sorted = e.value.toSorted { s -> s.id }
            record(id: e.key, scores: sorted.collect { s -> s.scores }.toList(),
                   summaries: sorted.collect { s -> s.summary }.toList())
        }.toList()
    }
    tables = SCIBMETRICS_COLLECT(
        per_dataset.map { p -> record(id: p.id, meta: null, scores: p.scores, summaries: p.summaries,
                                      scibmetrics_collect_args: null, output_prefix: p.id) }
    )

    emit:
    scores: Channel<Scores> = run_scores.map { s -> record(id: s.id, run: s.run, dataset: s.dataset, scores: s.scores) }
    tables: Channel<ScoreTable> = tables.map { t -> record(id: t.id, dataset: t.id, table: t.table, figure: t.figure) }
}
