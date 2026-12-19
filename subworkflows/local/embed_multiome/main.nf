nextflow.enable.types = true

include { MUON_WNN } from '../../../modules/cellgeni/muon/wnn'
include { MOFAPY2_MOFA } from '../../../modules/cellgeni/mofapy2/mofa'
include { SNAPATAC2_MULTISPECTRAL } from '../../../modules/cellgeni/snapatac2/multispectral'
include { Run; Embedding } from '../../../workflows/types'
include { mofaArgs; multispectralArgs; wnnArgs } from '../../../workflows/routes'

/*
 * EMBED_MULTIOME: the multiome routes, from runs to embeddings. A multiome run embeds both modalities of a shared-cell
 * folder in one step, from two runs of that folder, which its gex_run and atac_run name:
 *   multiome:wnn       wnn            WNN's kNN graph of the two runs' embeddings (their Harmony embeddings when they
 *                                     integrate), and its spectral embedding; the graph stands in for the kNN graph
 *                                     NEIGHBORS would compute
 *   multiome:mofa      mofa           MOFA+ of the matrices the two runs' embeddings read (through their masks)
 *   multiome:spectral  multispectral  snapATAC2's joint spectral embedding of the counts, in the features of the
 *                                     matrices the two runs' embeddings read (or of their masks)
 * A multiome run is a run of its folder's gex dataset (atlas.shared.gex.wnn), so its task ids, scib baseline and
 * figure colours are the gex dataset's; ASSEMBLE puts its embedding in both of the folder's objects.
 *
 *   STEP 1   inputs                    each run with its two runs' embeddings, joined by id (<unit>.gex.<gex_run> and
 *                                      <unit>.atac.<atac_run>)
 *   STEP 2   MUON_WNN, MOFAPY2_MOFA,   once per task, by step
 *            SNAPATAC2_MULTISPECTRAL
 *   STEP 3   back to runs              each run picks up its task's files
 */
workflow EMBED_MULTIOME {
    take:
    runs: Channel<Run>                      // the multiome runs, e.g. atlas.shared.gex.wnn
    embeddings: Channel<Embedding>          // every gex and atac embedding, e.g. atlas.shared.gex.pca
    neighbors_params: Map<String, String>   // [neighbors_n_neighbors: '15', neighbors_engine: 'gpu']: WNN's
                                            // neighbours per cell

    main:
    // STEP 1: inputs: record(task, step, run fields, gex_* and atac_* fields of the two input embeddings), one per run,
    // e.g. atlas.shared.gex.wnn with atlas.shared.gex.pca and atlas.shared.atac.lsi
    inputs = runs
        .map { r -> record(gex_id: "${r.unit}.gex.${r.params['gex_run']}",
                           atac_id: "${r.unit}.atac.${r.params['atac_run']}", task: "${r.dataset}.${r.tasks[r.steps[0]]}",
                           step: r.steps[0], id: r.id, run: r.run, dataset: r.dataset, unit: r.unit,
                           modality: r.modality, dir: r.dir, route: r.route, steps: r.steps, tasks: r.tasks,
                           params: r.params, adata: r.adata, nnz: r.nnz, n_batches: r.n_batches, n_labels: r.n_labels,
                           n_runs: r.n_runs) }
        .join(embeddings.map { e -> record(gex_id: e.id, gex_embedding: e.embedding, gex_processed: e.processed,
                                           gex_selected: e.selected, gex_counts: e.adata, gex_nnz: e.nnz,
                                           gex_params: e.params) }, by: 'gex_id')
        .join(embeddings.map { e -> record(atac_id: e.id, atac_embedding: e.embedding, atac_processed: e.processed,
                                           atac_selected: e.selected, atac_counts: e.adata, atac_nnz: e.nnz,
                                           atac_params: e.params) }, by: 'atac_id')
    // tasks: one per task (runs that share one give the same record: unique keeps one), e.g. atlas.shared.gex.wnn
    tasks = inputs
        .map { t -> record(id: t.task, step: t.step, params: t.params, gex_embedding: t.gex_embedding,
                           gex_processed: t.gex_processed, gex_selected: t.gex_selected, gex_counts: t.gex_counts,
                           gex_params: t.gex_params, atac_embedding: t.atac_embedding,
                           atac_processed: t.atac_processed, atac_selected: t.atac_selected,
                           atac_counts: t.atac_counts, atac_params: t.atac_params, nnz: t.gex_nnz + t.atac_nnz) }
        .unique()

    // STEP 2: one task per step kind
    // wnn: record(id, embedding, graph, summary), e.g. atlas.shared.gex.wnn (atlas.shared.gex.wnn.wnn.h5ad and
    // atlas.shared.gex.wnn.wnn.neighbors.h5ad)
    wnn = MUON_WNN(
        tasks.filter { t -> t.step == 'wnn' }
            .map { t -> record(id: t.id, gex: t.gex_embedding, atac: t.atac_embedding,
                               muon_wnn_args: wnnArgs(t.params, neighbors_params), output_prefix: t.id) }
    )
    // mofa: record(id, embedding, summary), e.g. atlas.shared.gex.mofa (atlas.shared.gex.mofa.mofa.h5ad)
    mofa = MOFAPY2_MOFA(
        tasks.filter { t -> t.step == 'mofa' }
            .map { t -> record(id: t.id, nnz: t.nnz, gex: t.gex_processed ?: t.gex_counts, gex_selected: t.gex_selected,
                               atac: t.atac_processed ?: t.atac_counts, atac_selected: t.atac_selected,
                               mofapy2_mofa_args: mofaArgs(t.params, t.gex_params, t.atac_params),
                               output_prefix: t.id) }
    )
    // spectral: record(id, embedding, summary), e.g. atlas.shared.gex.multispectral
    // (atlas.shared.gex.multispectral.multispectral.h5ad)
    spectral = SNAPATAC2_MULTISPECTRAL(
        tasks.filter { t -> t.step == 'multispectral' }
            .map { t -> record(id: t.id, nnz: t.nnz, gex: t.gex_counts, gex_features: t.gex_processed,
                               gex_selected: t.gex_selected, atac: t.atac_counts, atac_features: t.atac_processed,
                               atac_selected: t.atac_selected, snapatac2_multispectral_args: multispectralArgs(t.params),
                               output_prefix: t.id) }
    )
    // made: record(task, key, embedding, graph, summary), one per task
    made = wnn.map { o -> record(task: o.id, key: 'X_wnn', embedding: o.embedding, graph: o.graph, summary: o.summary) }
        .mix(mofa.map { o -> record(task: o.id, key: 'X_mofa', embedding: o.embedding, graph: null,
                                    summary: o.summary) })
        .mix(spectral.map { o -> record(task: o.id, key: 'X_multispectral', embedding: o.embedding, graph: null,
                                        summary: o.summary) })

    emit:
    // STEP 3. Channel<Embedding>, e.g. atlas.shared.gex.wnn: each run with its task's files, joined by task id (many
    // runs to one task); it read no matrix of its own dataset's chain (its inputs are other runs'), so processed and
    // selected are null
    embeddings: Channel<Embedding> = inputs
        .map { t -> record(task: t.task, id: t.id, run: t.run, dataset: t.dataset, unit: t.unit, modality: t.modality,
                           dir: t.dir, route: t.route, steps: t.steps, tasks: t.tasks, params: t.params,
                           adata: t.adata, nnz: t.nnz, n_batches: t.n_batches, n_labels: t.n_labels,
                           n_runs: t.n_runs) }
        .join(made, by: 'task')
        .map { e -> record(id: e.id, run: e.run, dataset: e.dataset, unit: e.unit, modality: e.modality, dir: e.dir,
                           route: e.route, steps: e.steps, tasks: e.tasks, task: e.task, key: e.key,
                           embedding: e.embedding, summaries: [e.summary], processed: null, processed_task: null,
                           selected: null, graph: e.graph, params: e.params, adata: e.adata, nnz: e.nnz,
                           n_batches: e.n_batches, n_labels: e.n_labels, n_runs: e.n_runs) }
}
