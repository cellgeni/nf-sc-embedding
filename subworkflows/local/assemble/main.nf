nextflow.enable.types = true

include { ANNDATA_ASSEMBLE } from '../../../modules/cellgeni/anndata/assemble'
include { ANNDATA_ASSEMBLE as ANNDATA_ASSEMBLE_EMBEDDINGS } from '../../../modules/cellgeni/anndata/assemble'
include { Embedding; Umap; Master; Arrays; Assembled } from '../../../workflows/types'

/*
 * ASSEMBLE: each dataset's embeddings in one object. Every dataset gets a slim one, its obs with every run's
 * embedding (obsm X_<run>) and, with --umap, its UMAP (obsm X_umap_<run>), a CSV and JSON listing them, and each
 * entry as a numpy file (rows in the slim object's cell order, which obs_names.txt gives); with --assemble, also a
 * copy of its counts object with the same obsm entries.
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/developers/flow.md
 *
 *   STEP 1   gather per dataset            a dataset's embeddings and UMAPs, as soon as every run has given its own
 *   STEP 2   ANNDATA_ASSEMBLE_EMBEDDINGS   once per dataset: the slim object and its numpy files (--slim --arrays)
 *   STEP 3   ANNDATA_ASSEMBLE              once per dataset, with --assemble: the counts object with the obsm entries
 *   STEP 4   back to runs                  each run picks up its numpy files
 *
 * Running example: examples/samplesheet.csv with examples/runs.yml and --scib, on atlas.gex: 5 runs give 5
 * embeddings and 5 UMAPs, so 10 obsm entries in atlas.gex.embeddings.h5ad.
 */
workflow ASSEMBLE {
    take:
    embeddings: Channel<Embedding>  // 36: one per run and dataset, e.g. atlas.gex.pca_grid-01
    umaps: Channel<Umap>            // 36: the runs' UMAPs, e.g. atlas.gex.pca_grid-01; none with --umap false
    with_umaps: Boolean             // true (--umap): every run also gives a UMAP
    assemble: Boolean               // false (--assemble): also copy each counts object with the obsm entries

    main:
    // STEP 1: gather per dataset
    // per_dataset: record(dataset, dir, adata, files, names, keys, summaries), 9, e.g. atlas.gex with 10 files. Each
    // run gives its embedding, named after the run, and its UMAP, named X_umap_<run>, each with the obsm key it has in
    // its file (X_pca, X_umap) and its step summary, so groupBy emits a dataset as soon as it has n_runs parts, or
    // twice that with UMAPs. The parts are sorted by name (capitals first: the UMAPs). An embedding from the
    // embeddings sheet has no step summary, so its dataset's parts pass none (summaries null).
    per_dataset = embeddings
        .map { e -> record(dataset: e.dataset, dir: e.dir, adata: e.adata, n_runs: e.n_runs, file: e.embedding,
                           key: e.key, summary: e.summaries ? e.summaries.last() : null, name: e.run) }
        .mix(umaps.map { u -> record(dataset: u.dataset, dir: u.dir, adata: u.adata, n_runs: u.n_runs, file: u.umap,
                                     key: 'X_umap', summary: u.summary, name: "X_umap_${u.run}") })
        .map { p -> tuple(p.dataset, p.n_runs * (with_umaps ? 2 : 1), p) }
        .groupBy()
        .map { group ->
            def sorted = group[1].toSorted { p -> p.name }
            record(dataset: "${group[0]}", dir: sorted[0].dir, adata: sorted[0].adata,
                   files: sorted.collect { p -> p.file }.toList(), names: sorted.collect { p -> p.name }.toList(),
                   keys: sorted.collect { p -> p.key }.toList(),
                   summaries: sorted.every { p -> p.summary != null } ? sorted.collect { p -> p.summary }.toList() : null)
        }

    // STEP 2: ANNDATA_ASSEMBLE_EMBEDDINGS, once per dataset
    // slim: record(id, meta, assembled, summary, table, arrays), 9, e.g. atlas.gex (atlas.gex.embeddings.h5ad: obs and
    // 10 obsm entries; atlas.gex.embeddings.json and .csv; atlas.gex.embeddings.arrays/: X_pca_grid-01.npy, ...,
    // X_umap_pca_grid-01.npy, ..., obs_names.txt)
    slim = ANNDATA_ASSEMBLE_EMBEDDINGS(
        per_dataset.map { p -> record(id: p.dataset, meta: null, adata: p.adata, embeddings: p.files, names: p.names,
                                      keys: p.keys, summaries: p.summaries, anndata_assemble_args: '--slim --arrays',
                                      output_prefix: "${p.dataset}.embeddings") }
    )

    // STEP 3: ANNDATA_ASSEMBLE, once per dataset, with --assemble
    // full: record(id, meta, assembled, summary, table), 9 with --assemble, else none, e.g. atlas.gex
    // (atlas.gex.assembled.h5ad: the counts object with 10 more obsm entries)
    full = ANNDATA_ASSEMBLE(
        per_dataset.filter { _p -> assemble }
            .map { p -> record(id: p.dataset, meta: null, adata: p.adata, embeddings: p.files, names: p.names,
                               keys: p.keys, summaries: p.summaries, anndata_assemble_args: null,
                               output_prefix: "${p.dataset}.assembled") }
    )

    // Each output back on its dataset's record (for its folder), joined by id
    folders = per_dataset.map { p -> record(id: p.dataset, dir: p.dir) }

    // STEP 4: back to runs
    // arrays: Arrays, 36, e.g. atlas.gex.pca_grid-01 (X_pca_grid-01.npy, X_umap_pca_grid-01.npy): each run with its
    // entries' numpy files in its dataset's arrays folder, joined by dataset (many runs to one)
    arrays = embeddings.map { e -> record(id: e.id, run: e.run, dataset: e.dataset) }
        .join(slim.map { s -> record(dataset: s.id, folder: s.arrays) }, by: 'dataset')
        .map { r -> record(id: r.id, embedding_npy: r.folder.resolve("X_${r.run}.npy"),
                           umap_npy: with_umaps ? r.folder.resolve("X_umap_${r.run}.npy") : null) }

    emit:
    // master: Master, 9, e.g. atlas.gex
    master: Channel<Master> = folders.join(slim, by: 'id')
        .map { m -> record(id: m.id, dataset: m.id, dir: m.dir, embeddings: m.assembled, table: m.table,
                           summary: m.summary, obs_names: m.arrays.resolve('obs_names.txt')) }
    // arrays: Arrays, 36, e.g. atlas.gex.pca_grid-01
    arrays: Channel<Arrays> = arrays
    // assembled: Assembled, 9 with --assemble, e.g. atlas.gex
    assembled: Channel<Assembled> = folders.join(full, by: 'id')
        .map { a -> record(id: a.id, dataset: a.id, dir: a.dir, assembled: a.assembled) }
}
