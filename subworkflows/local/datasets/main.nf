nextflow.enable.types = true

include { ADATA_CONCAT } from '../../../modules/cellgeni/adata/concat'
include { ADATA_SPLIT } from '../../../modules/cellgeni/adata/split'
include { ANNDATA_INSPECT } from '../../../modules/cellgeni/anndata/inspect'
include { Assay; Dataset } from '../../../workflows/types'

/*
 * The datasets embeddings are computed on (docs/architecture.md, "Inputs, datasets and batches"). `groups` lists
 * them, one per dataset name and modality: the samples that make it up and, for a single-row dataset, the obs
 * column to split it by.
 *   - one sample, no split: the sample's ingested object, as it is
 *   - several samples: concatenated with adata-cli once every member is ingested; the batch column (`batch_key`)
 *     holds the row ids, unless every member already has that column
 *   - split: one dataset per value, named <dataset>.<value>
 * Every dataset is then inspected: its cell and batch counts decide which runs and scores apply to it.
 */
workflow DATASETS {
    take:
    assays: Channel<Assay>
    groups: List<Map>
    batch_key: String
    concat_args: String
    inspect_args: String

    main:
    single = assays.flatMap { a ->
        groups.findAll { g -> g['modality'] == a.modality && g['samples'] == [a.sample] && !g['split_by'] }
            .collect { g -> record(id: "${g['name']}.${a.modality}", name: g['name'].toString(),
                                   modality: a.modality, samples: [a.sample], adata: a.adata, produced: a.produced) }
            .toList()
    }

    // Several samples: wait for every member, then concatenate them in samplesheet order
    pooled_groups = groups.findAll { g -> (g['samples'] as List).size() > 1 }.toList()
    pooled_inputs = assays.collect().flatMap { all ->
        pooled_groups.collect { g ->
            def members = (g['samples'] as List).collect { s ->
                all.find { a -> a.sample == s && a.modality == g['modality'] }
            }.toList()
            record(id: "${g['name']}.${g['modality']}", name: g['name'].toString(),
                   modality: g['modality'].toString(), keys: members.collect { a -> a.sample }.toList(),
                   adatas: members.collect { a -> a.adata }.toList())
        }.toList()
    }
    concatenated = ADATA_CONCAT(
        pooled_inputs.map { p -> record(id: p.id, meta: null, adatas: p.adatas, keys: p.keys, label: batch_key,
                                        adata_concat_args: concat_args, output_prefix: p.id) }
    )
    pooled = pooled_inputs.join(concatenated, by: 'id')
        .map { p -> record(id: p.id, name: p.name, modality: p.modality, samples: p.keys, adata: p.adata,
                           produced: true) }

    // One row split by an obs column: one dataset per value
    split_inputs = assays.flatMap { a ->
        groups.findAll { g -> g['modality'] == a.modality && g['samples'] == [a.sample] && g['split_by'] }
            .collect { g -> record(id: "${g['name']}.${a.modality}", name: g['name'].toString(),
                                   modality: a.modality, sample: a.sample, adata: a.adata,
                                   split_by: g['split_by'].toString()) }
            .toList()
    }
    split = ADATA_SPLIT(
        split_inputs.map { s -> record(id: s.id, meta: null, adata: s.adata, split_by: s.split_by,
                                       adata_split_args: null, output_prefix: s.id) }
    )
    parts = split_inputs.join(split, by: 'id').flatMap { s ->
        s.parts.collect { p ->
            def name = "${s.name}.${p.baseName}"
            record(id: "${name}.${s.modality}", name: name, modality: s.modality, samples: [s.sample],
                   adata: p, produced: true)
        }.toList()
    }

    candidates = single.mix(pooled).mix(parts)
    inspected = ANNDATA_INSPECT(
        candidates.map { d -> record(id: d.id, meta: null, adata: d.adata, anndata_inspect_args: inspect_args,
                                     output_prefix: d.id) }
    )
    datasets = candidates.join(inspected, by: 'id')
        .map { d -> record(id: d.id, name: d.name, modality: d.modality, samples: d.samples, adata: d.adata,
                           produced: d.produced, n_obs: d.n_obs.trim().toInteger(),
                           n_batches: d.n_batches.trim().toInteger(), nnz: d.nnz.trim().toLong(), summary: d.summary) }

    emit:
    datasets: Channel<Dataset> = datasets
}
