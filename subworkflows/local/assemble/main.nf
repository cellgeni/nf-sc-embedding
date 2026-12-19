nextflow.enable.types = true

include { ANNDATA_ASSEMBLE } from '../../../modules/cellgeni/anndata/assemble'
include { ANNDATA_ASSEMBLE as ANNDATA_ASSEMBLE_EMBEDDINGS } from '../../../modules/cellgeni/anndata/assemble'
include { ANNDATA_ASSEMBLE as ANNDATA_ASSEMBLE_SHARED } from '../../../modules/cellgeni/anndata/assemble'
include { Embedding; Neighbors; Lowdim; Master; Arrays; Assembled; ProcessedRow; ProcessedListing } from '../../../workflows/types'
include { routeEmbedding; stepParams } from '../../../workflows/routes'

/*
 * ASSEMBLE: each unit's embeddings, kNN graphs, UMAPs and t-SNEs, with a listing of each. A unit is a folder: a
 * dataset, or the two datasets of a shared folder (their runs together). Every unit gets a slim object, its obs with
 * every run's embedding (obsm X_<run>) and the low-dimensional visualisations --lowdim asks for (obsm X_umap_<run>,
 * X_tsne_<run>); a CSV and JSON listing per kind (embeddings, neighbors, umap, tsne), whose rows give each run's route,
 * task and parameters (and for an embedding, the processed matrix it read); each embedding, UMAP and t-SNE as a numpy
 * file and each graph as two npz files (rows in the slim object's cell order, which obs_names.txt gives); and the
 * processed matrices its embeddings read, with a listing of them. A shared folder's slim object is not published:
 * each of its datasets instead gets its counts object with its own runs' obsm entries and the folder's multiome runs'.
 * With --assemble, every other unit also gets a copy of its counts object with the obsm entries. Graphs are never put
 * in an object.
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/developers/flow.md
 *
 *   STEP 1   gather per unit               a unit's parts, as soon as every run has given its own
 *   STEP 2   ANNDATA_ASSEMBLE_EMBEDDINGS   once per unit: the slim object, its listings and its arrays
 *                                          (--slim --arrays)
 *   STEP 3   ANNDATA_ASSEMBLE              once per unit of one dataset, with --assemble: the counts object with the
 *                                          obsm entries
 *            ANNDATA_ASSEMBLE_SHARED       once per dataset of a shared folder: its counts object with its runs' and
 *                                          the multiome runs' obsm entries
 *   STEP 4   back to runs                  each run picks up its numpy and npz files
 *   STEP 5   processed matrices            once per unit: the matrices its embeddings read, one per task that wrote
 *                                          one, and their listing
 *
 * Running example: examples/samplesheet.csv with examples/runs.yml, --multiome_mode all and --scib. On atlas.gex, 5
 * runs give 5 embeddings, 5 graphs, 5 UMAPs and 5 t-SNEs, so 15 obsm entries in atlas.gex.embeddings.h5ad and 5 rows
 * in each listing; their PCAs read 2 processed matrices (hvg-01 and hvg-02). The shared folder atlas has 7 runs (5
 * gex, 2 atac), so 7 rows in each listing, 15 obsm entries in atlas.shared.gex.h5ad and 6 in atlas.shared.atac.h5ad,
 * and 3 processed matrices (hvg-01, hvg-02 and tfidf).
 */
workflow ASSEMBLE {
    take:
    embeddings: Channel<Embedding>  // 55: one per run and dataset, e.g. atlas.gex.pca_grid-01
    graphs: Channel<Neighbors>      // 55: the runs' kNN graphs, e.g. atlas.gex.pca_grid-01
    lowdims: Channel<Lowdim>        // 110: the runs' UMAPs and t-SNEs, e.g. atlas.gex.pca_grid-01.tsne; none with
                                    // --lowdim none
    methods: List<String>           // [umap, tsne] (--lowdim): every run also gives one of each
    assemble: Boolean               // false (--assemble): also copy each counts object of a unit of one dataset with
                                    // the obsm entries

    main:
    // STEP 1: gather per unit
    // per_unit: record(unit, dir, adata, own, parts), 12, e.g. atlas.gex with 20 parts, atlas.shared with 28. Each
    // run gives its embedding (listing embeddings, obsm X_<run>), its graph (listing neighbors, key obsp: the npz pair
    // only) and one part per --lowdim method (listing umap, obsm X_umap_<run>; listing tsne, obsm X_tsne_<run>), each
    // named after the run, so groupBy emits a unit as soon as it has n_runs times 2 plus the methods parts. A part's
    // fields are its listing's columns: route, task and processed (the task that wrote the matrix it read, empty when
    // it read the counts) for an embedding, the embedding's obsm key and task for a graph, UMAP or t-SNE (task ids
    // within the dataset: pca-01, hvg-01, pca-01.neighbors), then every parameter any run of that listing has, sorted,
    // empty where the run has none. Its
    // summaries are its step summaries, in route order (none from the embeddings sheet); dataset and adata are its
    // run's. The parts are in listing order, each listing's by run name. The unit's adata is its gex object when it
    // has one (a shared folder's two objects hold the same cells); own is whether it is a dataset of its own.
    per_unit = embeddings
        .map { e -> record(unit: e.unit, dataset: e.dataset, modality: e.modality, dir: e.dir, adata: e.adata,
                           n_runs: e.n_runs, order: 0, group: 'embeddings', name: e.run, file: e.embedding, key: e.key,
                           target: "X_${e.run}",
                           fixed: "route=${e.route};task=${localTask(e.task, e.dataset)};" +
                               "processed=${e.processed_task ? localTask(e.processed_task, e.dataset) : ''}",
                           params: e.params,
                           summaries: e.summaries) }
        .mix(graphs.map { g -> record(unit: g.unit, dataset: g.dataset, modality: g.modality, dir: g.dir,
                                      adata: g.adata, n_runs: g.n_runs, order: 1, group: 'neighbors', name: g.run,
                                      file: g.graph, key: 'obsp', target: '-',
                                      fixed: "embedding=X_${g.run};task=${localTask(g.task, g.dataset)}",
                                      params: g.params, summaries: [g.summary]) })
        .mix(lowdims.map { u -> record(unit: u.unit, dataset: u.dataset, modality: u.modality, dir: u.dir,
                                       adata: u.adata, n_runs: u.n_runs, order: u.method == 'umap' ? 2 : 3,
                                       group: u.method, name: u.run, file: u.coords, key: "X_${u.method}",
                                       target: "X_${u.method}_${u.run}",
                                       fixed: "embedding=X_${u.run};task=${localTask(u.task, u.dataset)}",
                                       params: u.params, summaries: [u.summary]) })
        .map { p -> tuple(p.unit, p.n_runs * (2 + methods.size()), p) }
        .groupBy()
        .map { group ->
            def by_name = group[1].toSorted { p -> p.name }
            def sorted = [0, 1, 2, 3].collectMany { o -> by_name.findAll { p -> p.order == o } }.toList()
            def parts = sorted.collect { p ->
                def columns = sorted.findAll { q -> q.group == p.group }.collectMany { q -> q.params.keySet() }
                    .toUnique().toSorted()
                def fields = columns.inject(p.fixed) { acc, k -> "${acc};${k}=${p.params[k] ?: ''}" }
                record(dataset: p.dataset, adata: p.adata, group: p.group, name: p.name, file: p.file, key: p.key,
                       target: p.target, fields: fields, summaries: p.summaries, joint: p.modality == 'multiome')
            }.toList()
            def gex = sorted.find { p -> p.modality == 'gex' } ?: sorted[0]
            record(unit: "${group[0]}", dir: sorted[0].dir, adata: gex.adata,
                   own: sorted.every { p -> p.dataset == "${group[0]}" }, parts: parts)
        }

    // STEP 2: ANNDATA_ASSEMBLE_EMBEDDINGS, once per unit
    // slim: record(id, assembled, listings, tables, arrays), 12, e.g. atlas.gex (atlas.gex.embeddings.h5ad: obs
    // and 15 obsm entries; atlas.gex.embeddings.embeddings.csv, .neighbors.csv, .umap.csv and .tsne.csv, with their
    // JSON; atlas.gex.embeddings.arrays/: obs_names.txt, embeddings/pca_grid-01.npy, ...,
    // neighbors/pca_grid-01.connectivities.npz, neighbors/pca_grid-01.distances.npz, ..., umap/pca_grid-01.npy, ...,
    // tsne/pca_grid-01.npy, ...)
    slim = ANNDATA_ASSEMBLE_EMBEDDINGS(
        per_unit.map { d ->
            record(id: d.unit, adata: d.adata, embeddings: d.parts.collect { p -> p.file }.toList(),
                   names: d.parts.collect { p -> p.name }.toList(), keys: d.parts.collect { p -> p.key }.toList(),
                   targets: d.parts.collect { p -> p.target }.toList(),
                   fields: d.parts.collect { p -> p.fields }.toList(),
                   groups: d.parts.collect { p -> p.group }.toList(),
                   summaries: d.parts.collectMany { p -> p.summaries }.toList(),
                   summary_names: d.parts.collectMany { p -> p.summaries.collect { _s -> "${p.group}/${p.name}" } }
                       .toList(),
                   anndata_assemble_args: '--slim --arrays', output_prefix: "${d.unit}.embeddings")
        }
    )

    // STEP 3: ANNDATA_ASSEMBLE, once per unit of one dataset, with --assemble
    // full: record(id, assembled, listings, tables, arrays), 9 with --assemble, else none, e.g. atlas.gex
    // (atlas.gex.assembled.h5ad: the counts object with 15 more obsm entries; graphs are left out)
    full = ANNDATA_ASSEMBLE(
        per_unit.filter { d -> assemble && d.own }
            .map { d ->
                def entries = d.parts.findAll { p -> p.key != 'obsp' }
                record(id: d.unit, adata: d.adata, embeddings: entries.collect { p -> p.file }.toList(),
                       names: entries.collect { p -> p.name }.toList(), keys: entries.collect { p -> p.key }.toList(),
                       targets: entries.collect { p -> p.target }.toList(), fields: null,
                       groups: entries.collect { p -> p.group }.toList(), summaries: null, summary_names: null,
                       anndata_assemble_args: null, output_prefix: "${d.unit}.assembled")
            }
    )
    // shared_sets: record(id, dir, adata, parts), 6, e.g. atlas.shared.gex: each dataset of a shared folder with its
    // own runs' obsm entries and the multiome runs' (which are runs of the gex dataset; graphs left out), its own
    // first
    shared_sets = per_unit.filter { d -> !d.own }
        .flatMap { d ->
            d.parts.collect { p -> p.dataset }.toUnique().collect { dataset ->
                def entries = d.parts.findAll { p -> p.dataset == dataset && p.key != 'obsp' }.toList() +
                    d.parts.findAll { p -> p.joint && p.dataset != dataset && p.key != 'obsp' }.toList()
                record(id: dataset, dir: d.dir, adata: entries[0].adata, parts: entries)
            }.toList()
        }
    // ANNDATA_ASSEMBLE_SHARED, once per dataset of a shared folder
    // objects: record(id, assembled, listings, tables, arrays), 6, e.g. atlas.shared.gex
    // (atlas.shared.gex.h5ad: its counts with the obsm entries of its 5 runs; atlas.shared.atac.h5ad has its 2)
    objects = ANNDATA_ASSEMBLE_SHARED(
        shared_sets.map { d ->
            record(id: d.id, adata: d.adata, embeddings: d.parts.collect { p -> p.file }.toList(),
                   names: d.parts.collect { p -> p.name }.toList(), keys: d.parts.collect { p -> p.key }.toList(),
                   targets: d.parts.collect { p -> p.target }.toList(), fields: null,
                   groups: d.parts.collect { p -> p.group }.toList(), summaries: null, summary_names: null,
                   anndata_assemble_args: null, output_prefix: d.id)
        }
    )

    // Each output back on its unit's record (for its folder), joined by id
    folders = per_unit.map { p -> record(id: p.unit, dir: p.dir, own: p.own) }

    // STEP 4: back to runs
    // arrays: Arrays, 55, e.g. atlas.gex.pca_grid-01 (embeddings/pca_grid-01.npy,
    // neighbors/pca_grid-01.connectivities.npz and .distances.npz, umap/pca_grid-01.npy, tsne/pca_grid-01.npy): each
    // run with its entries' files in its unit's arrays folder, joined by unit (many runs to one)
    arrays = embeddings.map { e -> record(id: e.id, run: e.run, unit: e.unit) }
        .join(slim.map { s -> record(unit: s.id, folder: s.arrays) }, by: 'unit')
        .map { r -> record(id: r.id, embedding_npy: r.folder.resolve("embeddings/${r.run}.npy"),
                           connectivities_npz: r.folder.resolve("neighbors/${r.run}.connectivities.npz"),
                           distances_npz: r.folder.resolve("neighbors/${r.run}.distances.npz"),
                           umap_npy: 'umap' in methods ? r.folder.resolve("umap/${r.run}.npy") : null,
                           tsne_npy: 'tsne' in methods ? r.folder.resolve("tsne/${r.run}.npy") : null) }

    // STEP 5: processed matrices, once per unit
    // processed_sets: record(unit, dir, rows, table), 12, e.g. atlas.gex with 2 rows: a unit's embeddings, gathered as
    // in STEP 1 (n_runs of them), and the matrices they read, once per task that wrote one, in task order:
    // record(id, dataset, dir, task, steps, h5ad, params), e.g. atlas.gex.hvg-01 (steps log1pnorm>hvg, and the
    // parameters of those steps). table is their listing: name, steps, then every parameter of any row, sorted, empty
    // where a row's steps do not read it. A unit whose runs all read the counts has no rows. (A shared folder's two
    // modalities have different steps, so their task names never meet.)
    processed_sets = embeddings
        .map { e -> tuple(e.unit, e.n_runs, e) }
        .groupBy()
        .map { group ->
            def made = group[1].findAll { e -> e.processed != null }.toSorted { e -> e.processed_task }
            def all = made.collect { e ->
                def cut = e.steps.indexOf(routeEmbedding()[e.route])
                def steps = (0..<cut).collect { i -> e.steps[i] }.toList()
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
            record(unit: "${group[0]}", dir: made ? made[0].dir : '', rows: rows, table: lines.join('\n') + '\n')
        }
    // listings: record(id, table), one per unit with processed matrices, e.g. atlas.gex (atlas.gex.processed.csv),
    // written once every unit is gathered (collectFile waits for its whole channel)
    listings = processed_sets.filter { d -> d.rows.size() > 0 }
        .collectFile { d -> ["${d.unit}.processed.csv", "${d.table}"] }
        .map { f -> record(id: f.name.substring(0, f.name.length() - '.processed.csv'.length()), table: f) }

    emit:
    // master: Master, 12, e.g. atlas.gex: the slim object (null for a shared folder), its listings (umap's and tsne's
    // null when --lowdim leaves them out) and its cells
    master: Channel<Master> = folders.join(slim, by: 'id')
        .map { m ->
            def stem = "${m.id}.embeddings"
            record(id: m.id, dataset: m.id, dir: m.dir, embeddings: m.own ? m.assembled : null,
                   table: named(m.tables, "${stem}.embeddings.csv"),
                   listing: named(m.listings, "${stem}.embeddings.json"),
                   neighbors_table: named(m.tables, "${stem}.neighbors.csv"),
                   neighbors_listing: named(m.listings, "${stem}.neighbors.json"),
                   umap_table: named(m.tables, "${stem}.umap.csv"), umap_listing: named(m.listings, "${stem}.umap.json"),
                   tsne_table: named(m.tables, "${stem}.tsne.csv"), tsne_listing: named(m.listings, "${stem}.tsne.json"),
                   obs_names: m.arrays.resolve('obs_names.txt'))
        }
    // arrays: Arrays, 55, e.g. atlas.gex.pca_grid-01
    arrays: Channel<Arrays> = arrays
    // assembled: Assembled, 9 with --assemble, e.g. atlas.gex
    assembled: Channel<Assembled> = folders.join(full, by: 'id')
        .map { a -> record(id: a.id, dataset: a.id, dir: a.dir, assembled: a.assembled) }
    // shared: Assembled, 6, e.g. atlas.shared.gex: each shared dataset's object back on its record, joined by id
    // (main.nf publishes it as the dataset's counts object)
    shared: Channel<Assembled> = shared_sets.map { d -> record(id: d.id, dir: d.dir) }
        .join(objects, by: 'id')
        .map { o -> record(id: o.id, dataset: o.id, dir: o.dir, assembled: o.assembled) }
    // processed: ProcessedRow, one per processed matrix, 2 on atlas.gex, e.g. atlas.gex.hvg-01
    processed: Channel<ProcessedRow> = processed_sets.flatMap { d ->
        d.rows.collect { r -> record(id: r.id, dataset: r.dataset, dir: r.dir, task: r.task, steps: r.steps, h5ad: r.h5ad) }
            .toList()
    }
    // processed_listings: ProcessedListing, one per unit with processed matrices, e.g. atlas.gex, its listing back on
    // its folder, joined by id
    processed_listings: Channel<ProcessedListing> = processed_sets.map { d -> record(id: d.unit, dir: d.dir) }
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
