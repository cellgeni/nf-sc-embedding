nextflow.enable.types = true

include { ADATA_CONCAT } from '../../../modules/cellgeni/adata/concat'
include { ADATA_SPLIT } from '../../../modules/cellgeni/adata/split'
include { ANNDATA_INSPECT } from '../../../modules/cellgeni/anndata/inspect'
include { Member; Assay; Dataset } from '../../../workflows/types'

/*
 * DATASETS: the datasets embeddings are computed on (docs/developers/architecture.md, "Inputs, datasets and batches"), from
 * the samplesheet's members and their ingested assays.
 *   - one member, no split: the assay's object, as it is
 *   - several members: concatenated with adata-cli, in samplesheet order, once the dataset's own members are
 *     ingested; the batch column (`batch_key`) holds the sample ids, unless every member already has that column
 *   - split: one dataset per value of the split column, named <dataset>.<value>; the values shared, gex and atac
 *     are refused, as their folders would meet a multiome dataset's (<dataset>/<value> beside <dataset>/gex)
 * Every dataset is then inspected: its cell and batch counts decide which runs and scores apply to it. Each carries
 * its Members' folders (dir, shared); under --multiome_mode shared, a dataset with both modalities has no dir of its
 * own and is only the input of SHARED.
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/developers/flow.md
 *
 *   STEP 1   each dataset's members, gathered once they are ingested
 *   STEP 2   ADATA_CONCAT     once per pooled dataset
 *   STEP 3   ADATA_SPLIT      once per split dataset: one object per value of the split column
 *   STEP 4   ANNDATA_INSPECT  once per dataset: its cells, batches and stored values
 *
 * Running example: examples/samplesheet.csv, whose 11 members make 8 groups and 9 datasets (pbmc's donor column is
 * taken to hold two values, D1 and D2):
 *
 *   group        members         step  datasets
 *   S1.gex       S1              1     S1.gex        (and S1.atac, S2.gex, S2.atac, S3.gex the same way)
 *   atlas.gex    S1, S2, S3      2     atlas.gex
 *   atlas.atac   S1, S2          2     atlas.atac    S3 has no ATAC file, so it is not a member
 *   pbmc.gex     pbmc (donor)    3     pbmc.D1.gex, pbmc.D2.gex
 */
workflow DATASETS {
    take:
    members: Channel<Member>  // 11: one per samplesheet row and modality, e.g. atlas.gex's S1.gex
    assays: Channel<Assay>    // 6: from INGEST, one per sample and modality, e.g. S1.gex
    batch_key: String         // 'sample': the obs column ADATA_CONCAT writes each member's sample id into
    concat_args: String       // '--join outer': adata-cli concat's options (--concat_join)
    inspect_args: String      // "--batch-key 'sample' --label-key 'celltype'": the columns ANNDATA_INSPECT counts

    main:
    // STEP 1: each dataset's members, gathered once they are ingested
    // sizes: record(dataset, n_members), 8, e.g. atlas.gex (3). groupBy without a size emits each group when the
    // members end, which is at launch: the samplesheet is read before any task starts.
    sizes = members.map { m -> tuple(m.dataset, m) }
        .groupBy()
        .map { group -> record(dataset: "${group[0]}", n_members: group[1].size()) }
    // groups: record(id, name, modality, split_by, dir, shared, samples, adatas), 8, e.g. atlas.gex. Each member gets
    // its dataset's size and its ingested file (INGEST's output, joined back by assay), then groupBy emits a dataset
    // as soon as its own members are in. The members are put back in samplesheet order.
    groups = members.join(sizes, by: 'dataset')
        .join(assays.map { a -> record(assay: a.id, adata: a.adata) }, by: 'assay')
        .map { m -> tuple(m.dataset, m.n_members, m) }
        .groupBy()
        .map { group ->
            def sorted = group[1].toSorted { m -> m.position }
            record(id: "${group[0]}", name: sorted[0].name, modality: sorted[0].modality, split_by: sorted[0].split_by,
                   dir: sorted[0].dir, shared: sorted[0].shared, samples: sorted.collect { m -> m.sample }.toList(),
                   adatas: sorted.collect { m -> m.adata }.toList())
        }
    // single: record(id, name, modality, samples, dir, shared, adata), 5, e.g. S1.gex: a one-member dataset without a
    // split is its member's object
    single = groups.filter { g -> g.adatas.size() == 1 && !g.split_by }
        .map { g -> record(id: g.id, name: g.name, modality: g.modality, samples: g.samples, dir: g.dir,
                           shared: g.shared, adata: g.adatas[0]) }

    // STEP 2: ADATA_CONCAT, once per pooled dataset
    // pooled_groups: 2: atlas.gex, atlas.atac
    pooled_groups = groups.filter { g -> g.adatas.size() > 1 }
    // concatenated: record(id, adata), 2, e.g. atlas.gex (atlas.gex.h5ad, obs 'sample' = S1, S2 or S3)
    concatenated = ADATA_CONCAT(
        pooled_groups.map { g -> record(id: g.id, adatas: g.adatas, keys: g.samples, label: batch_key,
                                        adata_concat_args: concat_args, output_prefix: g.id) }
    )
    // pooled: record(id, name, modality, samples, dir, shared, adata), 2, e.g. atlas.gex: the concatenated object,
    // joined back
    pooled = pooled_groups.join(concatenated, by: 'id')
        .map { g -> record(id: g.id, name: g.name, modality: g.modality, samples: g.samples, dir: g.dir,
                           shared: g.shared, adata: g.adata) }

    // STEP 3: ADATA_SPLIT, once per split dataset
    // split_groups: 1: pbmc.gex (split by donor). main.nf allows a split only on a one-row dataset.
    split_groups = groups.filter { g -> g.split_by }
    // split: record(id, parts, manifest), 1: pbmc.gex, with parts [pbmc.gex/D1.h5ad, pbmc.gex/D2.h5ad]
    // (cells without a value: NA.h5ad)
    split = ADATA_SPLIT(
        split_groups.map { g -> record(id: g.id, adata: g.adatas[0], split_by: g.split_by,
                                       adata_split_args: null, output_prefix: g.id) }
    )
    // parts: record(id, name, modality, samples, dir, shared, adata), 2, e.g. pbmc.D1.gex: one dataset per part, named
    // after the part's file (D1.h5ad -> pbmc.D1), in a folder of its own inside the split dataset's (pbmc/D1). A value
    // that is a reserved name stops the run. (The check is a map: an error raised in flatMap is reported only as an
    // UndeclaredThrowableException.)
    parts = split_groups.join(split, by: 'id')
        .map { g ->
            def reserved = g.parts.collect { p -> p.baseName }.findAll { v -> v in ['shared', 'gex', 'atac'] }.toList()
            if (reserved) {
                error("Dataset ${g.name} is split by ${g.split_by}, whose values ${reserved.join(', ')} are reserved " +
                      '(shared, gex and atac name the folders of a multiome dataset): rename them in that column')
            }
            g
        }
        .flatMap { g ->
            g.parts.collect { p ->
                def name = "${g.name}.${p.baseName}"
                record(id: "${name}.${g.modality}", name: name, modality: g.modality, samples: g.samples,
                       dir: g.dir ? "${g.dir}/${p.baseName}" : null,
                       shared: g.shared ? "${g.shared}/${p.baseName}" : null, adata: p)
            }.toList()
        }

    // STEP 4: ANNDATA_INSPECT, once per dataset
    // candidates: 9: single, pooled and parts, in the order they arrive
    candidates = single.mix(pooled).mix(parts)
    // inspected: record(id, summary, n_obs, n_batches, n_labels, nnz, n_spatial_dims, elements), 9, e.g. atlas.gex.
    // The counts and the elements are the text of a file each, so Strings that end with a newline.
    inspected = ANNDATA_INSPECT(
        candidates.map { d -> record(id: d.id, adata: d.adata, anndata_inspect_args: inspect_args,
                                     output_prefix: d.id) }
    )

    emit:
    // Channel<Dataset>, 9, e.g. atlas.gex, in the order their inspections finish: each candidate with its
    // inspection, joined back by id; each is its own unit
    datasets: Channel<Dataset> = candidates.join(inspected, by: 'id')
        .map { d -> record(id: d.id, name: d.name, unit: d.id, modality: d.modality, samples: d.samples, dir: d.dir,
                           shared: d.shared, adata: d.adata, n_obs: d.n_obs.trim().toInteger(),
                           n_batches: d.n_batches.trim().toInteger(), n_labels: d.n_labels.trim().toInteger(),
                           n_spatial_dims: d.n_spatial_dims.trim().toInteger(),
                           elements: d.elements.trim().tokenize(','),
                           nnz: d.nnz.trim().toLong(),
                           summary: d.summary) }
}
