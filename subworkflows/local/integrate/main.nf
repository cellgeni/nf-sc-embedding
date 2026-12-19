nextflow.enable.types = true

include { HARMONYPY_HARMONY } from '../../../modules/cellgeni/harmonypy/harmony'
include { RAPIDSSINGLECELL_HARMONY } from '../../../modules/cellgeni/rapidssinglecell/harmony'
include { Embedding } from '../../../workflows/types'
include { harmonyArgs } from '../../../workflows/routes'

/*
 * INTEGRATE: the batch integration of the runs that ask for one (the runs sheet's integrate: harmony), after their
 * route's embedding. Harmony corrects the embedding once per Harmony task: runs that agree on the embedding and on
 * Harmony's parameters share it. Every other run passes through as it is.
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/developers/flow.md
 *
 *   STEP 1   HARMONYPY_HARMONY  once per Harmony task, on its embedding task's output and the dataset's batch column;
 *            RAPIDSSINGLECELL_HARMONY for the tasks whose engine is gpu (harmony_engine)
 *   STEP 2   back to runs       each run that integrates picks up its Harmony task's embedding (obsm X_harmony), and
 *                               its task becomes the Harmony task, which the kNN graph, the UMAP and scib then share
 *
 * Running example: examples/samplesheet.csv with examples/runs.yml, --multiome_mode all and --scib. examples/runs.yml
 * has no integrating run; an entry `route: gex:pca, integrate: harmony` would add the run pca_harmony to the datasets
 * with two or more batches (atlas.gex, atlas.shared.gex), with the task atlas.gex.harmony on atlas.gex.pca-01, the
 * PCA it shares with pca.
 */
workflow INTEGRATE {
    take:
    embeddings: Channel<Embedding>  // 59: one per run and dataset, the baselines included, e.g. atlas.gex.pca_grid-01

    main:
    // STEP 1: HARMONYPY_HARMONY or RAPIDSSINGLECELL_HARMONY, once per Harmony task, by its engine
    // tasks: record(id, adata, embedding, key, args, engine), e.g. atlas.gex.harmony on atlas.gex.pca-01's
    // embedding. Runs that share a task give the same record: unique keeps one.
    tasks = embeddings.filter { e -> 'harmony' in e.steps }
        .map { e -> record(id: "${e.dataset}.${e.tasks['harmony']}", adata: e.adata, embedding: e.embedding, key: e.key,
                           args: harmonyArgs(e.params), engine: e.params['harmony_engine']) }
        .unique()
    // corrected: record(id, embedding, summary), e.g. atlas.gex.harmony (atlas.gex.harmony.harmony.h5ad: cell names,
    // obsm['X_harmony']), from the CPU tasks and the GPU ones
    corrected_cpu = HARMONYPY_HARMONY(
        tasks.filter { t -> t.engine != 'gpu' }
            .map { t -> record(id: t.id, adata: t.adata, embedding: t.embedding, embedding_key: t.key,
                               harmonypy_harmony_args: t.args, output_prefix: t.id) }
    )
    corrected_gpu = RAPIDSSINGLECELL_HARMONY(
        tasks.filter { t -> t.engine == 'gpu' }
            .map { t -> record(id: t.id, adata: t.adata, embedding: t.embedding, embedding_key: t.key,
                               rapidssinglecell_harmony_args: t.args, output_prefix: t.id) }
    )
    corrected = corrected_cpu.mix(corrected_gpu)

    emit:
    // STEP 2. Channel<Embedding>, 59, e.g. atlas.gex.pca_harmony: each run that integrates with its Harmony task's
    // embedding, joined by task id (many runs to one task), and its summaries extended; the others as they came
    embeddings: Channel<Embedding> = embeddings.filter { e -> !('harmony' in e.steps) }
        .mix(
            embeddings.filter { e -> 'harmony' in e.steps }
                .map { e -> record(harmony_task: "${e.dataset}.${e.tasks['harmony']}", id: e.id, run: e.run,
                                   dataset: e.dataset, unit: e.unit, modality: e.modality, dir: e.dir, route: e.route,
                                   steps: e.steps, tasks: e.tasks, summaries: e.summaries, processed: e.processed,
                                   processed_task: e.processed_task, selected: e.selected, params: e.params, adata: e.adata,
                                   nnz: e.nnz,
                                   n_batches: e.n_batches, n_labels: e.n_labels, n_runs: e.n_runs) }
                .join(corrected.map { c -> record(harmony_task: c.id, corrected: c.embedding, summary: c.summary) },
                      by: 'harmony_task')
                .map { e -> record(id: e.id, run: e.run, dataset: e.dataset, unit: e.unit, modality: e.modality,
                                   dir: e.dir, route: e.route, steps: e.steps, tasks: e.tasks, task: e.harmony_task,
                                   key: 'X_harmony', embedding: e.corrected, summaries: e.summaries + [e.summary],
                                   processed: e.processed, processed_task: e.processed_task, selected: e.selected,
                                   graph: null, params: e.params,
                                   adata: e.adata, nnz: e.nnz, n_batches: e.n_batches, n_labels: e.n_labels,
                                   n_runs: e.n_runs) }
        )
}
