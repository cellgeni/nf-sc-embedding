nextflow.enable.types = true

include { SCANPY_NEIGHBORS } from '../../../modules/cellgeni/scanpy/neighbors'
include { RAPIDSSINGLECELL_NEIGHBORS } from '../../../modules/cellgeni/rapidssinglecell/neighbors'
include { Embedding; Neighbors } from '../../../workflows/types'
include { neighborsArgs } from '../../../workflows/routes'

/*
 * NEIGHBORS: the kNN graph of every embedding, once per embedding task (runs that share one share its graph), by
 * exact search on both engines. UMAP reads it, and each run's graph is published as two npz files (ASSEMBLE). An
 * embedding that comes with a graph of its own (a WNN run's: Embedding.graph) keeps it, and no task runs for it.
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/developers/flow.md
 *
 *   STEP 1   SCANPY_NEIGHBORS   once per embedding task: a slim object with obsp connectivities and distances;
 *            RAPIDSSINGLECELL_NEIGHBORS instead when neighbors_engine is gpu
 *   STEP 2   back to runs       each run picks up its embedding task's graph
 *
 * Running example: examples/samplesheet.csv with examples/runs.yml, --multiome_mode all and --scib, on the pooled
 * dataset atlas.gex, where 5 runs have 4 PCA tasks, so 4 graph tasks:
 *
 *   run           embedding task    graph task
 *   pca           atlas.gex.pca-01  atlas.gex.pca-01.neighbors
 *   pca_grid-01   atlas.gex.pca-02  atlas.gex.pca-02.neighbors
 *   pca_grid-02   atlas.gex.pca-03  atlas.gex.pca-03.neighbors
 *   pca_grid-03   atlas.gex.pca-04  atlas.gex.pca-04.neighbors
 *   pca_grid-04   atlas.gex.pca-01  atlas.gex.pca-01.neighbors   the same embedding as pca, so the same graph
 */
workflow NEIGHBORS {
    take:
    embeddings: Channel<Embedding>          // 55: one per run and dataset, e.g. atlas.gex.pca_grid-01
    neighbors_params: Map<String, String>   // [neighbors_n_neighbors: '15', neighbors_engine: 'gpu']

    main:
    // STEP 1: SCANPY_NEIGHBORS or RAPIDSSINGLECELL_NEIGHBORS, once per embedding task, by neighbors_engine
    // tasks: record(id, embedding, key), 4 on atlas.gex, e.g. atlas.gex.pca-02.neighbors. Runs that share an embedding
    // task give the same record: unique keeps one.
    tasks = embeddings.filter { e -> e.graph == null }
        .map { e -> record(id: "${e.task}.neighbors", embedding: e.embedding, key: e.key) }
        .unique()
    def engine = neighbors_params['neighbors_engine']
    // graphs: record(id, neighbors, summary), 4 on atlas.gex, e.g. atlas.gex.pca-02.neighbors
    // (atlas.gex.pca-02.neighbors.neighbors.h5ad), from the GPU module with --engine auto
    graphs_cpu = SCANPY_NEIGHBORS(
        tasks.filter { _t -> engine != 'gpu' }
            .map { t -> record(id: t.id, embedding: t.embedding, embedding_key: t.key,
                               scanpy_neighbors_args: neighborsArgs(neighbors_params), output_prefix: t.id) }
    )
    graphs_gpu = RAPIDSSINGLECELL_NEIGHBORS(
        tasks.filter { _t -> engine == 'gpu' }
            .map { t -> record(id: t.id, embedding: t.embedding, embedding_key: t.key,
                               rapidssinglecell_neighbors_args: neighborsArgs(neighbors_params), output_prefix: t.id) }
    )
    // own: record(id, neighbors, summary), one per embedding task with a graph of its own, e.g. atlas.shared.gex.wnn:
    // its graph and the embedding step's summary, under the embedding task's id
    own = embeddings.filter { e -> e.graph != null }
        .map { e -> record(id: e.task, neighbors: e.graph, summary: e.summaries[e.summaries.size() - 1]) }
        .unique()
    graphs = graphs_cpu.mix(graphs_gpu).mix(own)
    // An own graph's parameters: WNN's neighbours per cell are neighbors_n_neighbors, on the CPU
    def own_params = [neighbors_engine: 'cpu', neighbors_n_neighbors: neighbors_params['neighbors_n_neighbors']]

    emit:
    // STEP 2: back to runs. Neighbors, 36, e.g. atlas.gex.pca_grid-01: each run with its embedding task's graph,
    // joined by graph task id (many runs to one task); an embedding with its own graph, by its embedding task's id
    neighbors: Channel<Neighbors> = embeddings
        .map { e -> record(task: e.graph != null ? e.task : e.task + '.neighbors', own: e.graph != null, id: e.id,
                           run: e.run, dataset: e.dataset, unit: e.unit, modality: e.modality, dir: e.dir, embedding_task: e.task, key: e.key, embedding: e.embedding,
                           adata: e.adata, nnz: e.nnz, n_batches: e.n_batches, n_runs: e.n_runs) }
        .join(graphs.map { g -> record(task: g.id, graph: g.neighbors, summary: g.summary) }, by: 'task')
        .map { n -> record(id: n.id, run: n.run, dataset: n.dataset, unit: n.unit, modality: n.modality, dir: n.dir,
                           embedding_task: n.embedding_task, key: n.key, embedding: n.embedding, task: n.task,
                           graph: n.graph, summary: n.summary, params: n.own ? own_params : neighbors_params,
                           adata: n.adata, nnz: n.nnz, n_batches: n.n_batches, n_runs: n.n_runs) }
}
