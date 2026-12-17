nextflow.enable.types = true

include { ANNDATA_ASSEMBLE } from '../../../modules/cellgeni/anndata/assemble'
include { Embedding; Umap; Assembled } from '../../../workflows/types'

/*
 * ASSEMBLE: one object per dataset, its counts object with every run's embedding (obsm X_<run>) and, with --plot, its
 * UMAP (obsm X_umap_<run>).
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/flow.md
 *
 *   STEP 1   gather per dataset  a dataset's embeddings and UMAPs, as soon as every run has given its own
 *   STEP 2   ANNDATA_ASSEMBLE    once per dataset
 *
 * Running example: examples/samplesheet.csv with examples/runs.yml and --scib, on atlas.rna: 6 runs give 6
 * embeddings and 6 UMAPs, so 12 obsm entries in atlas.rna's assembled object.
 */
workflow ASSEMBLE {
    take:
    embeddings: Channel<Embedding>  // 45: one per run and dataset, e.g. atlas.rna.pca_grid-01; none if --assemble false
    umaps: Channel<Umap>            // 45: the runs' UMAPs, e.g. atlas.rna.pca_grid-01; none with --plot false
    with_umaps: Boolean             // true (--plot): every run also gives a UMAP

    main:
    // STEP 1: gather per dataset
    // per_dataset: record(dataset, adata, files, names), 9, e.g. atlas.rna with 12 files. Each run gives its
    // embedding, named after the run, and its UMAP, named X_umap_<run>, so groupBy emits a dataset as soon as it has
    // n_runs parts, or twice that with UMAPs. The parts are sorted by name (capitals first: the UMAPs).
    per_dataset = embeddings
        .map { e -> record(dataset: e.dataset, adata: e.adata, n_runs: e.n_runs, file: e.embedding, name: e.run) }
        .mix(umaps.map { u -> record(dataset: u.dataset, adata: u.adata, n_runs: u.n_runs, file: u.umap,
                                     name: "X_umap_${u.run}") })
        .map { p -> tuple(p.dataset, p.n_runs * (with_umaps ? 2 : 1), p) }
        .groupBy()
        .map { group ->
            def sorted = group[1].toSorted { p -> p.name }
            record(dataset: "${group[0]}", adata: sorted[0].adata, files: sorted.collect { p -> p.file }.toList(),
                   names: sorted.collect { p -> p.name }.toList())
        }

    // STEP 2: ANNDATA_ASSEMBLE, once per dataset
    // assembled: record(id, meta, assembled), 9, e.g. atlas.rna (atlas.rna.h5ad: the counts object with 12 more
    // obsm entries)
    assembled = ANNDATA_ASSEMBLE(
        per_dataset.map { p -> record(id: p.dataset, meta: null, adata: p.adata, embeddings: p.files, names: p.names,
                                      anndata_assemble_args: null, output_prefix: p.dataset) }
    )

    emit:
    // Assembled, 9, e.g. atlas.rna
    assembled: Channel<Assembled> = assembled.map { a -> record(id: a.id, dataset: a.id, assembled: a.assembled) }
}
