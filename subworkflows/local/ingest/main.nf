nextflow.enable.types = true

include { ADATA_CONVERT } from '../../../modules/cellgeni/adata/convert'
include { ADATA_ATTACHOBS } from '../../../modules/cellgeni/adata/attachobs'
include { Sample; Assay } from '../../../workflows/types'

/*
 * One AnnData per modality of each sample, ingested once however many datasets the sample belongs to. 10x inputs
 * (an .h5 file or an mtx folder) are converted with adata-cli; AnnData inputs (.h5ad, .zarr) are used as given.
 * Cell metadata is then attached and/or barcodes are made unique per sample when asked; a sample's own metadata
 * file wins over the global one. `produced` marks the objects this subworkflow wrote.
 */
workflow INGEST {
    take:
    samples: Channel<Sample>
    cell_metadata: Path?
    barcode_delimiter: String?
    attach_args: String

    main:
    // A sample listed in several datasets has one row per dataset: ingest it once
    unique = samples.map { s -> record(id: s.id, rna: s.rna, atac: s.atac, metadata: s.metadata) }.unique()
    rna = unique.filter { s -> s.rna }
        .map { s -> record(id: "${s.id}.rna", sample: s.id, modality: 'rna', source: s.rna,
                           metadata: s.metadata ?: cell_metadata) }
    atac = unique.filter { s -> s.atac }
        .map { s -> record(id: "${s.id}.atac", sample: s.id, modality: 'atac', source: s.atac,
                           metadata: s.metadata ?: cell_metadata) }
    assays = rna.mix(atac)

    // 10x inputs -> AnnData
    tenx = assays.filter { a -> !isAnnData(a.source) }
    converted = ADATA_CONVERT(
        tenx.map { a -> record(id: a.id, meta: null, source: a.source, adata_convert_args: convertArgs(a.modality, a.source),
                               output_prefix: a.id) }
    )
    stored = assays.filter { a -> isAnnData(a.source) }
        .map { a -> record(id: a.id, sample: a.sample, modality: a.modality, adata: a.source, metadata: a.metadata,
                           produced: false) }
        .mix(
            tenx.join(converted, by: 'id')
                .map { a -> record(id: a.id, sample: a.sample, modality: a.modality, adata: a.adata,
                                   metadata: a.metadata, produced: true) }
        )

    // Cell metadata and/or barcode suffix
    attach = stored.filter { st -> st.metadata || barcode_delimiter }
    attached = ADATA_ATTACHOBS(
        attach.map { st -> record(id: st.id, meta: null, adata: st.adata, metadata: st.metadata, sample_id: st.sample,
                                  adata_attachobs_args: attach_args, output_prefix: st.id) }
    )
    ready = stored.filter { st -> !(st.metadata || barcode_delimiter) }
        .mix(
            attach.join(attached, by: 'id')
                .map { st -> record(id: st.id, sample: st.sample, modality: st.modality, adata: st.adata,
                                    metadata: st.metadata, produced: true) }
        )

    emit:
    assays: Channel<Assay> = ready.map { st -> record(id: st.id, sample: st.sample, modality: st.modality,
                                                      adata: st.adata, produced: st.produced) }
}

def isAnnData(path: Path) -> Boolean {
    return path.name.endsWith('.h5ad') || path.name.endsWith('.zarr')
}

// --feature-type for the 10x inputs adata-cli takes it for: any .h5, and an mtx folder with a features.tsv (not a
// three-column genes.tsv, whose third column adata-cli does not read). RNA var names are gene symbols, made unique.
def convertArgs(modality: String, source: Path) -> String {
    def typed = source.isDirectory()
        ? source.resolve('features.tsv.gz').exists() || source.resolve('features.tsv').exists()
        : source.name.endsWith('.h5')
    def featureType = modality == 'atac' ? 'Peaks' : 'Gene Expression'
    return (typed ? "--feature-type '${featureType}' " : '') + (modality == 'rna' ? '--var-names gene_symbols --make-unique' : '')
}
