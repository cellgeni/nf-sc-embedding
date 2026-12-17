nextflow.enable.types = true

include { ANNDATA_ASSEMBLE } from '../../../modules/cellgeni/anndata/assemble'
include { ANNDATA_ASSEMBLE as ANNDATA_ASSEMBLE_EMBEDDINGS } from '../../../modules/cellgeni/anndata/assemble'
include { Embedding; Neighbors; Umap; Master; Arrays; Assembled; ProcessedRow; ProcessedListing } from '../../../workflows/types'
include { stepParams } from '../../../workflows/routes'

/*
 * ASSEMBLE: each dataset's embeddings, kNN graphs and UMAPs, with a listing of each. Every dataset gets a slim object,
 * its obs with every run's embedding (obsm X_<run>) and, with --umap, its UMAP (obsm X_umap_<run>); a CSV and JSON
 * listing per kind (embeddings, neighbors, umap), whose rows give each run's route, task and parameters (and for an
 * embedding, the processed matrix it read); each embedding and UMAP as a numpy file and each graph as two npz files
 * (rows in the slim object's cell order, which obs_names.txt gives); and the processed matrices its embeddings read,
 * with a listing of them. With --assemble, also a copy of its counts object with the same obsm entries (graphs are
 * never put in an object).
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/developers/flow.md
 *
 *   STEP 1   gather per dataset            a dataset's parts, as soon as every run has given its own
 *   STEP 2   ANNDATA_ASSEMBLE_EMBEDDINGS   once per dataset: the slim object, its listings and its arrays
 *                                          (--slim --arrays)
 *   STEP 3   ANNDATA_ASSEMBLE              once per dataset, with --assemble: the counts object with the obsm entries
 *   STEP 4   back to runs                  each run picks up its numpy and npz files
 *   STEP 5   processed matrices            once per dataset: the matrices its embeddings read, one per task that
 *                                          wrote one, and their listing
 *
 * Running example: examples/samplesheet.csv with examples/runs.yml and --scib, on atlas.gex: 5 runs give 5
 * embeddings, 5 graphs and 5 UMAPs, so 10 obsm entries in atlas.gex.embeddings.h5ad and 5 rows in each listing; their
 * PCAs read 2 processed matrices (hvg-01 and hvg-02).
 */
workflow ASSEMBLE {
    take:
    embeddings: Channel<Embedding>  // 36: one per run and dataset, e.g. atlas.gex.pca_grid-01
    graphs: Channel<Neighbors>      // 36: the runs' kNN graphs, e.g. atlas.gex.pca_grid-01
    umaps: Channel<Umap>            // 36: the runs' UMAPs, e.g. atlas.gex.pca_grid-01; none with --umap false
    with_umaps: Boolean             // true (--umap): every run also gives a UMAP
    assemble: Boolean               // false (--assemble): also copy each counts object with the obsm entries

    main:
    // STEP 1: gather per dataset
    // per_dataset: record(dataset, dir, adata, parts), 9, e.g. atlas.gex with 15 parts. Each run gives its
    // embedding (listing embeddings, obsm X_<run>), its graph (listing neighbors, key obsp: the npz pair only) and,
    // with --umap, its UMAP (listing umap, obsm X_umap_<run>), each named after the run, so groupBy emits a dataset as
    // soon as it has n_runs times 2, or 3, parts. A part's fields are its listing's columns: route, task and processed
    // (the task that wrote the matrix it read, empty when it read the counts) for an embedding, the embedding's obsm key
    // and task for a graph or UMAP (task ids within the dataset: pca-01, hvg-01, pca-01.neighbors), then every
    // parameter any run of that listing has, sorted, empty where the run has none. Its
    // summaries are its step summaries, in route order (none from the embeddings sheet). The parts are in listing
    // order, each listing's by run name.
    per_dataset = embeddings
        .map { e -> record(dataset: e.dataset, dir: e.dir, adata: e.adata, n_runs: e.n_runs, order: 0,
                           group: 'embeddings', name: e.run, file: e.embedding, key: e.key, target: "X_${e.run}",
                           fixed: "route=${e.route};task=${localTask(e.task, e.dataset)};" +
                               "processed=${e.processed_task ? localTask(e.processed_task, e.dataset) : ''}",
                           params: e.params,
                           summaries: e.summaries) }
        .mix(graphs.map { g -> record(dataset: g.dataset, dir: g.dir, adata: g.adata, n_runs: g.n_runs, order: 1,
                                      group: 'neighbors', name: g.run, file: g.graph, key: 'obsp', target: '-',
                                      fixed: "embedding=X_${g.run};task=${localTask(g.task, g.dataset)}",
                                      params: g.params, summaries: [g.summary]) })
        .mix(umaps.map { u -> record(dataset: u.dataset, dir: u.dir, adata: u.adata, n_runs: u.n_runs, order: 2,
                                     group: 'umap', name: u.run, file: u.umap, key: 'X_umap', target: "X_umap_${u.run}",
                                     fixed: "embedding=X_${u.run};task=${localTask(u.task, u.dataset)}",
                                     params: u.params, summaries: [u.summary]) })
        .map { p -> tuple(p.dataset, p.n_runs * (with_umaps ? 3 : 2), p) }
        .groupBy()
        .map { group ->
            def by_name = group[1].toSorted { p -> p.name }
            def sorted = [0, 1, 2].collectMany { o -> by_name.findAll { p -> p.order == o } }.toList()
            def parts = sorted.collect { p ->
                def columns = sorted.findAll { q -> q.group == p.group }.collectMany { q -> q.params.keySet() }
                    .toUnique().toSorted()
                record(group: p.group, name: p.name, file: p.file, key: p.key, target: p.target,
                       fields: columns.inject(p.fixed) { acc, k -> "${acc};${k}=${p.params[k] ?: ''}" },
                       summaries: p.summaries)
            }.toList()
            record(dataset: "${group[0]}", dir: sorted[0].dir, adata: sorted[0].adata, parts: parts)
        }

    // STEP 2: ANNDATA_ASSEMBLE_EMBEDDINGS, once per dataset
    // slim: record(id, meta, assembled, listings, tables, arrays), 9, e.g. atlas.gex (atlas.gex.embeddings.h5ad: obs
    // and 10 obsm entries; atlas.gex.embeddings.embeddings.csv, .neighbors.csv and .umap.csv, with their JSON;
    // atlas.gex.embeddings.arrays/: obs_names.txt, embeddings/pca_grid-01.npy, ...,
    // neighbors/pca_grid-01.connectivities.npz, neighbors/pca_grid-01.distances.npz, ..., umap/pca_grid-01.npy, ...)
    slim = ANNDATA_ASSEMBLE_EMBEDDINGS(
        per_dataset.map { d ->
            record(id: d.dataset, meta: null, adata: d.adata, embeddings: d.parts.collect { p -> p.file }.toList(),
                   names: d.parts.collect { p -> p.name }.toList(), keys: d.parts.collect { p -> p.key }.toList(),
                   targets: d.parts.collect { p -> p.target }.toList(),
                   fields: d.parts.collect { p -> p.fields }.toList(),
                   groups: d.parts.collect { p -> p.group }.toList(),
                   summaries: d.parts.collectMany { p -> p.summaries }.toList(),
                   summary_names: d.parts.collectMany { p -> p.summaries.collect { _s -> "${p.group}/${p.name}" } }
                       .toList(),
                   anndata_assemble_args: '--slim --arrays', output_prefix: "${d.dataset}.embeddings")
        }
    )

    // STEP 3: ANNDATA_ASSEMBLE, once per dataset, with --assemble
    // full: record(id, meta, assembled, listings, tables, arrays), 9 with --assemble, else none, e.g. atlas.gex
    // (atlas.gex.assembled.h5ad: the counts object with 10 more obsm entries; graphs are left out)
    full = ANNDATA_ASSEMBLE(
        per_dataset.filter { _d -> assemble }
            .map { d ->
                def entries = d.parts.findAll { p -> p.key != 'obsp' }
                record(id: d.dataset, meta: null, adata: d.adata, embeddings: entries.collect { p -> p.file }.toList(),
                       names: entries.collect { p -> p.name }.toList(), keys: entries.collect { p -> p.key }.toList(),
                       targets: entries.collect { p -> p.target }.toList(), fields: null,
                       groups: entries.collect { p -> p.group }.toList(), summaries: null, summary_names: null,
                       anndata_assemble_args: null, output_prefix: "${d.dataset}.assembled")
            }
    )

    // Each output back on its dataset's record (for its folder), joined by id
    folders = per_dataset.map { p -> record(id: p.dataset, dir: p.dir) }

    // STEP 4: back to runs
    // arrays: Arrays, 36, e.g. atlas.gex.pca_grid-01 (embeddings/pca_grid-01.npy,
    // neighbors/pca_grid-01.connectivities.npz and .distances.npz, umap/pca_grid-01.npy): each run with its entries'
    // files in its dataset's arrays folder, joined by dataset (many runs to one)
    arrays = embeddings.map { e -> record(id: e.id, run: e.run, dataset: e.dataset) }
        .join(slim.map { s -> record(dataset: s.id, folder: s.arrays) }, by: 'dataset')
        .map { r -> record(id: r.id, embedding_npy: r.folder.resolve("embeddings/${r.run}.npy"),
                           connectivities_npz: r.folder.resolve("neighbors/${r.run}.connectivities.npz"),
                           distances_npz: r.folder.resolve("neighbors/${r.run}.distances.npz"),
                           umap_npy: with_umaps ? r.folder.resolve("umap/${r.run}.npy") : null) }

    // STEP 5: processed matrices, once per dataset
    // processed_sets: record(dataset, dir, rows, table), 9, e.g. atlas.gex with 2 rows: a dataset's embeddings,
    // gathered as in STEP 1 (n_runs of them), and the matrices they read, once per task that wrote one, in task order:
    // record(id, dataset, dir, task, steps, h5ad, params), e.g. atlas.gex.hvg-01 (steps log1pnorm>hvg, and the
    // parameters of those steps). table is their listing: name, steps, then every parameter of any row, sorted, empty
    // where a row's steps do not read it. A dataset whose runs all read the counts has no rows.
    processed_sets = embeddings
        .map { e -> tuple(e.dataset, e.n_runs, e) }
        .groupBy()
        .map { group ->
            def made = group[1].findAll { e -> e.processed != null }.toSorted { e -> e.processed_task }
            def all = made.collect { e ->
                def steps = e.steps.findAll { s -> s != e.steps.last() }.toList()
                def keys = steps.collectMany { s -> stepParams()[s] }.toUnique().toList()
                record(id: e.processed_task, dataset: e.dataset, dir: e.dir, task: localTask(e.processed_task, e.dataset),
                       steps: steps.join('>'), h5ad: e.processed, params: e.params.subMap(keys))
            }.toList()
            def ids = all.collect { r -> r.id }.toList()
            def rows = (0..<all.size()).findAll { i -> ids.indexOf(ids[i]) == i }.collect { i -> all[i] }.toList()
            def columns = rows.collectMany { r -> r.params.keySet() }.toUnique().toSorted().toList()
            def lines = [(['name', 'steps'] + columns).join(',')] + rows.collect { r ->
                ([r.task, r.steps] + columns.collect { k -> csvField("${r.params[k] ?: ''}") }.toList()).join(',')
            }.toList()
            record(dataset: "${group[0]}", dir: made ? made[0].dir : '', rows: rows, table: lines.join('\n') + '\n')
        }
    // listings: record(id, table), one per dataset with processed matrices, e.g. atlas.gex
    // (atlas.gex.processed.csv), written once every dataset is gathered (collectFile waits for its whole channel)
    listings = processed_sets.filter { d -> d.rows.size() > 0 }
        .collectFile { d -> ["${d.dataset}.processed.csv", "${d.table}"] }
        .map { f -> record(id: f.name.substring(0, f.name.length() - '.processed.csv'.length()), table: f) }

    emit:
    // master: Master, 9, e.g. atlas.gex: the slim object, its listings (umap's null without --umap) and its cells
    master: Channel<Master> = folders.join(slim, by: 'id')
        .map { m ->
            def stem = "${m.id}.embeddings"
            record(id: m.id, dataset: m.id, dir: m.dir, embeddings: m.assembled,
                   table: named(m.tables, "${stem}.embeddings.csv"),
                   listing: named(m.listings, "${stem}.embeddings.json"),
                   neighbors_table: named(m.tables, "${stem}.neighbors.csv"),
                   neighbors_listing: named(m.listings, "${stem}.neighbors.json"),
                   umap_table: named(m.tables, "${stem}.umap.csv"), umap_listing: named(m.listings, "${stem}.umap.json"),
                   obs_names: m.arrays.resolve('obs_names.txt'))
        }
    // arrays: Arrays, 36, e.g. atlas.gex.pca_grid-01
    arrays: Channel<Arrays> = arrays
    // assembled: Assembled, 9 with --assemble, e.g. atlas.gex
    assembled: Channel<Assembled> = folders.join(full, by: 'id')
        .map { a -> record(id: a.id, dataset: a.id, dir: a.dir, assembled: a.assembled) }
    // processed: ProcessedRow, one per processed matrix, 2 on atlas.gex, e.g. atlas.gex.hvg-01
    processed: Channel<ProcessedRow> = processed_sets.flatMap { d ->
        d.rows.collect { r -> record(id: r.id, dataset: r.dataset, dir: r.dir, task: r.task, steps: r.steps, h5ad: r.h5ad) }
            .toList()
    }
    // processed_listings: ProcessedListing, one per dataset with processed matrices, e.g. atlas.gex, its listing back
    // on its folder, joined by id
    processed_listings: Channel<ProcessedListing> = processed_sets.map { d -> record(id: d.dataset, dir: d.dir) }
        .join(listings, by: 'id')
}

// A task's id within its dataset: the task id without the dataset's id and the dot after it
//
//   'atlas.gex.pca-01.neighbors', 'atlas.gex' -> 'pca-01.neighbors'
def localTask(task: String, dataset: String) -> String {
    return task.substring(dataset.length() + 1)
}

// A CSV field, quoted when it holds a comma, a quote or a line break
//
//   'sample' -> 'sample';  'a,b' -> '"a,b"'
def csvField(value: String) -> String {
    if (value.contains(',') || value.contains('"') || value.contains('\n')) {
        return '"' + value.replace('"', '""') + '"'
    }
    return value
}

// The file of that name among a task's output files, or null when there is none
//
//   [atlas.gex.embeddings.embeddings.csv, atlas.gex.embeddings.neighbors.csv], 'atlas.gex.embeddings.umap.csv' -> null
def named(files: Set<Path>, name: String) -> Path? {
    return files.find { f -> f.name == name }
}
