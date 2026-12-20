nextflow.enable.types = true

include { ANNDATA_INTERSECT } from '../../../modules/cellgeni/anndata/intersect'
include { ANNDATA_INSPECT } from '../../../modules/cellgeni/anndata/inspect'
include { Dataset } from '../../../workflows/types'

/*
 * SHARED: the cells both modalities of a multiome dataset share (--multiome_mode shared or all), as two datasets in
 * one folder, its shared unit: <name>.shared.gex and <name>.shared.atac, cut to the cell names the dataset's gex and
 * atac objects share, both in the gex object's cell order. A pooled dataset's samples without both modalities drop
 * out on their own: their cells are in one object only. main.nf gives the shared datasets to the runs of both
 * modalities, and ASSEMBLE, VISUALISE and EVALUATE gather the runs of both in the one folder.
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/developers/flow.md
 *
 *   STEP 1   pair                each dataset's gex and atac, as soon as both are inspected
 *   STEP 2   ANNDATA_INTERSECT   once per pair: both objects cut to the cells they share, in one order
 *   STEP 3   ANNDATA_INSPECT     once per shared dataset
 *
 * Running example: examples/samplesheet.csv with --multiome_mode all, where S1, S2 and atlas have both modalities
 * (atlas's S3 has gex only, so it is left out of atlas's shared cells, with a warning at launch):
 *
 *   pair                   shared datasets                          folder
 *   S1.gex, S1.atac        S1.shared.gex, S1.shared.atac            samples/S1
 *   S2.gex, S2.atac        S2.shared.gex, S2.shared.atac            samples/S2
 *   atlas.gex, atlas.atac  atlas.shared.gex, atlas.shared.atac      atlas
 */
workflow SHARED {
    take:
    datasets: Channel<Dataset>  // 6: the own-cell datasets that have a shared folder, e.g. atlas.gex
    inspect_args: String        // "--batch-key 'sample' --label-key 'celltype'": the columns ANNDATA_INSPECT counts

    main:
    // STEP 1: pair
    // pairs: record(id, name, folder, samples, gex, atac, nnz), 3, e.g. atlas.shared: a dataset's gex and atac,
    // gathered by name as soon as both have arrived (groupBy, 2), with the samples both have and the larger store's
    // stored values
    pairs = datasets
        .map { d -> tuple(d.name, 2, d) }
        .groupBy()
        .map { group ->
            def gex = group[1].find { d -> d.modality == 'gex' }
            def atac = group[1].find { d -> d.modality == 'atac' }
            record(id: "${group[0]}.shared", name: "${group[0]}", folder: gex.shared,
                   samples: gex.samples.findAll { s -> s in atac.samples }.toList(), gex: gex.adata, atac: atac.adata,
                   nnz: [gex.nnz, atac.nnz].max())
        }

    // STEP 2: ANNDATA_INTERSECT, once per pair
    // cut: record(id, first, second, obs_names, summary), 3, e.g. atlas.shared (atlas.shared.gex.h5ad,
    // atlas.shared.atac.h5ad, atlas.shared.obs_names.txt). A pair that shares no cell stops the run.
    cut = ANNDATA_INTERSECT(
        pairs.map { p -> record(id: p.id, nnz: p.nnz, first: p.gex, second: p.atac,
                                first_name: "${p.id}.gex", second_name: "${p.id}.atac", anndata_intersect_args: null,
                                output_prefix: p.id) }
    )
    // candidates: record(id, name, unit, modality, samples, dir, adata), 6, e.g. atlas.shared.gex: each cut object
    // with its pair's fields, joined back by id
    candidates = pairs.join(cut, by: 'id').flatMap { p ->
        [
            record(id: "${p.id}.gex", name: p.name, unit: p.id, modality: 'gex', samples: p.samples, dir: p.folder,
                   adata: p.first),
            record(id: "${p.id}.atac", name: p.name, unit: p.id, modality: 'atac', samples: p.samples, dir: p.folder,
                   adata: p.second)
        ]
    }

    // STEP 3: ANNDATA_INSPECT, once per shared dataset
    // inspected: record(id, summary, n_obs, n_batches, n_labels, nnz, n_spatial_dims, elements), 6, e.g.
    // atlas.shared.gex
    inspected = ANNDATA_INSPECT(
        candidates.map { d -> record(id: d.id, adata: d.adata, anndata_inspect_args: inspect_args,
                                     output_prefix: d.id) }
    )

    emit:
    // Channel<Dataset>, 6, e.g. atlas.shared.gex: each shared dataset with its inspection, joined back by id
    datasets: Channel<Dataset> = candidates.join(inspected, by: 'id')
        .map { d -> record(id: d.id, name: d.name, unit: d.unit, modality: d.modality, samples: d.samples, dir: d.dir,
                           shared: null, adata: d.adata, n_obs: d.n_obs.trim().toInteger(),
                           n_batches: d.n_batches.trim().toInteger(), n_labels: d.n_labels.trim().toInteger(),
                           n_spatial_dims: d.n_spatial_dims.trim().toInteger(),
                           elements: d.elements.trim().tokenize(','),
                           nnz: d.nnz.trim().toLong(),
                           summary: d.summary) }
}
