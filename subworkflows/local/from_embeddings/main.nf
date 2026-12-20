nextflow.enable.types = true

include { ANNDATA_INSPECT } from '../../../modules/cellgeni/anndata/inspect'
include { ANNDATA_ASSEMBLE as ANNDATA_ASSEMBLE_IMPORTED } from '../../../modules/cellgeni/anndata/assemble'
include { Dataset; Embedding; Imported } from '../../../workflows/types'

/*
 * FROM_EMBEDDINGS: the datasets and embeddings of a launch that starts from existing embeddings (--embeddings), as
 * DATASETS and the EMBED_* subworkflows give them in a full run, so the UMAPs, t-SNEs, figures, scores (against a
 * baseline computed from the counts objects) and slim objects follow in the same way. The counts objects are read where the
 * sheet points, never copied.
 *
 *   STEP 1   each dataset's rows, gathered
 *   STEP 2   ANNDATA_INSPECT             once per dataset: its cells, batches and stored values
 *   STEP 3   ANNDATA_ASSEMBLE_IMPORTED   once per dataset: a slim object of its cells with each row's embedding as
 *                                        obsm['X_<run>'], read from its .h5ad or .zarr without any count matrix
 *   STEP 4   the Dataset and Embedding records
 *
 * Running example: tests/data/embeddings_gex.csv (-profile test_embeddings), 4 rows: runs pca and scvi on S1.gex (an
 * .h5ad, in its default folder S1) and on S2.gex (a .zarr store, in the folder its row names, second/S2), two batches
 * each
 */
workflow FROM_EMBEDDINGS {
    take:
    imported: Channel<Imported>  // 4: one per row of the embeddings sheet, e.g. S2.gex.scvi
    inspect_args: String         // "--batch-key 'sample' --label-key 'celltype'": the columns ANNDATA_INSPECT counts

    main:
    // STEP 1: each dataset's rows, gathered
    // per_dataset: record(id, name, unit, modality, dir, adata, files, keys, names), 2, e.g. S2.gex with 2 rows.
    // groupBy emits a dataset as soon as its n_rows rows are in (at launch: the sheet is read before any task starts);
    // they are sorted by run name.
    per_dataset = imported
        .map { i -> tuple(i.dataset, i.n_rows, i) }
        .groupBy()
        .map { group ->
            def sorted = group[1].toSorted { i -> i.run }
            record(id: "${group[0]}", name: sorted[0].name, unit: sorted[0].unit, modality: sorted[0].modality,
                   dir: sorted[0].dir, adata: sorted[0].adata, files: sorted.collect { i -> i.embeddings }.toList(),
                   keys: sorted.collect { i -> i.key }.toList(), names: sorted.collect { i -> i.run }.toList())
        }

    // STEP 2: ANNDATA_INSPECT, once per dataset
    // inspected: record(id, summary, n_obs, n_batches, n_labels, nnz, n_spatial_dims, elements), 2, e.g. S2.gex. The
    // counts and the elements are the text of a file each, so Strings that end with a newline.
    inspected = ANNDATA_INSPECT(
        per_dataset.map { d -> record(id: d.id, adata: d.adata, anndata_inspect_args: inspect_args,
                                      output_prefix: d.id) }
    )

    // STEP 3: ANNDATA_ASSEMBLE_IMPORTED, once per dataset
    // slim: record(id, assembled, listings, tables, arrays), 2, e.g. S2.gex (S2.gex.imported.h5ad: obs and
    // obsm X_pca and X_scvi; S2.gex.imported.csv lists them). An embedding holding a cell the dataset lacks fails the
    // task; one lacking a cell of the dataset (NaN in the slim object, which UMAP, t-SNE and scib cannot use) stops the
    // run here. (The check is a map: an error raised in flatMap is reported only as an UndeclaredThrowableException.)
    slim = ANNDATA_ASSEMBLE_IMPORTED(
        per_dataset.map { d -> record(id: d.id, adata: d.adata, embeddings: d.files, names: d.names,
                                      keys: d.keys, targets: null, fields: null, groups: null, summaries: null,
                                      summary_names: null, anndata_assemble_args: '--slim',
                                      output_prefix: "${d.id}.imported") }
    ).map { s ->
        def problems = missingCells(s.tables.find { f -> f.name == "${s.id}.imported.csv" }.text, s.id)
        if (problems) {
            error(problems.join('\n'))
        }
        s
    }

    // STEP 4: the Dataset and Embedding records
    // datasets: Dataset, 2, e.g. S2.gex: each dataset with its inspection, joined back by id. Its samples are not
    // known.
    datasets = per_dataset.join(inspected, by: 'id')
        .map { d -> record(id: d.id, name: d.name, unit: d.unit, modality: d.modality, samples: [], dir: d.dir,
                           shared: null, adata: d.adata, n_obs: d.n_obs.trim().toInteger(),
                           n_batches: d.n_batches.trim().toInteger(), n_labels: d.n_labels.trim().toInteger(),
                           n_spatial_dims: d.n_spatial_dims.trim().toInteger(),
                           elements: d.elements.trim().tokenize(','),
                           nnz: d.nnz.trim().toLong(),
                           summary: d.summary) }

    emit:
    // datasets: Dataset, 2, e.g. S2.gex
    datasets: Channel<Dataset> = datasets
    // embeddings: Embedding, 4, e.g. S2.gex.scvi: each row with its dataset's counts and slim object, joined by
    // dataset (many rows to one); its embedding is obsm['X_<run>'] there. A row of a multiome route (a gex row of a
    // shared folder in index/embeddings.csv) is a multiome embedding again, which ASSEMBLE puts in both of the folder's
    // objects; its WNN graph is not in the sheet, so NEIGHBORS computes a kNN graph of the embedding instead.
    embeddings: Channel<Embedding> = imported
        .join(datasets.map { d -> record(dataset: d.id, nnz: d.nnz, n_batches: d.n_batches, n_labels: d.n_labels) },
              by: 'dataset')
        .join(slim.map { s -> record(dataset: s.id, slim: s.assembled) }, by: 'dataset')
        .map { i -> record(id: i.id, run: i.run, dataset: i.dataset, unit: i.unit,
                           modality: i.route.startsWith('multiome:') ? 'multiome' : i.modality, dir: i.dir,
                           route: i.route, steps: [], tasks: [:], task: i.id, key: "X_${i.run}", embedding: i.slim,
                           summaries: [], processed: null, processed_task: null, selected: null, graph: null,
                           params: i.params, adata: i.adata, nnz: i.nnz, n_batches: i.n_batches,
                           n_labels: i.n_labels, n_runs: i.n_runs) }
}

// The embeddings of a dataset's slim object of imported embeddings that lack some of its cells, as messages, from the
// object's table (ANNDATA_ASSEMBLE's CSV: name, key, n_dims, n_missing, device, runtime_s), whose n_missing column is
// found by its header
//
//   'name,key,n_dims,n_missing,device,runtime_s\npca,X_pca,50,0,,\nscvi,X_scvi,10,25,,\n', 'S2.gex'
//     -> ["Run scvi of S2.gex: 25 of the dataset's cells are not in its embedding, which must hold every cell of
//          the counts object (adata)"]
def missingCells(table: String, dataset: String) -> List<String> {
    // tokenize drops empty fields, so each field gets a space first (empty cells stay fields). A stub's table is empty.
    def lines = table.readLines().findAll { line -> line }
        .collect { line -> line.replace(',', ' ,').tokenize(',').collect { f -> f.trim() }.toList() }.toList()
    if (lines.size() < 2) {
        return []
    }
    def column = lines[0].indexOf('n_missing')
    return (1..<lines.size()).collect { i -> lines[i] }.findAll { r -> r[column] != '0' }
        .collect { r ->
            "Run ${r[0]} of ${dataset}: ${r[column]} of the dataset's cells are not in its embedding, which must hold " +
                'every cell of the counts object (adata)'
        }.toList()
}
