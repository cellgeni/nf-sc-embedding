nextflow.enable.types = true

include { ADATA_CONVERT as ADATA_CONVERT_RNA } from '../../../modules/cellgeni/adata/convert'
include { ADATA_CONVERT as ADATA_CONVERT_ATAC } from '../../../modules/cellgeni/adata/convert'
include { ADATA_CONVERT as ADATA_CONVERT_RENAME } from '../../../modules/cellgeni/adata/convert'
include { ADATA_ATTACHOBS } from '../../../modules/cellgeni/adata/attachobs'
include { Sample; Assay } from '../../../workflows/types'

/*
 * INGEST: the samples, as one AnnData per modality of each sample (an assay).
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/flow.md
 *
 *   STEP 1   one assay per sample and modality
 *   STEP 2   ADATA_CONVERT_RNA, _ATAC  a 10x input (.h5 file or mtx folder) into an .h5ad of the modality's
 *                                     features; RNA features are named by gene id
 *            ADATA_CONVERT_RENAME     with --barcode_delimiter, an AnnData input too, only to rename its cells
 *            With --barcode_delimiter, every assay's cells are named <barcode><delimiter><sample>, with the original
 *            names in obs `barcode`. The --batch_key column is added later, when DATASETS pools samples.
 *   STEP 3   ADATA_ATTACHOBS          a sample's metadata CSV into obs; cells without a row are dropped
 *
 * A sample is ingested once however many datasets it belongs to; DATASETS then passes on, pools or splits the
 * assays. `produced` marks the objects this subworkflow wrote: main.nf publishes those, and only records the path of
 * an input used as it is.
 *
 * Running example: examples/samplesheet.csv, without --barcode_delimiter. The 4 samples give 6 assays, of which
 * STEP 2 converts 3 (S2.rna, S2.atac, S3.rna) and STEP 3 rewrites 2 (S1.rna, S1.atac); pbmc.rna is used as it is.
 */
workflow INGEST {
    take:
    samples: Channel<Sample>  // 4: S1, S2, S3, pbmc. Every file the samplesheet names for each sample
    name_args: String         // '' (no --barcode_delimiter): ADATA_CONVERT's cell naming, less the sample's --key,
                              // e.g. "--index-unique '_' --keep-obs-names barcode"
    attach_args: String       // '': ADATA_ATTACHOBS's --on, the obs column matched to the metadata barcodes

    main:
    // STEP 1: one assay per sample and modality
    // unique: one per sample (4), the fields ingest reads. A sample listed in several datasets comes once.
    unique = samples.map { s -> record(id: s.id, rna: s.rna, atac: s.atac, metadata: s.metadata) }.unique()
    // assays: record(id, sample, modality, source, metadata), 6: S1.rna, S1.atac, S2.rna, S2.atac, S3.rna, pbmc.rna.
    // S2's two assays have the same source, a Cell Ranger ARC .h5 file with both modalities.
    assays = unique.filter { s -> s.rna }
        .map { s -> record(id: "${s.id}.rna", sample: s.id, modality: 'rna', source: s.rna, metadata: s.metadata) }
        .mix(
            unique.filter { s -> s.atac }
                .map { s -> record(id: "${s.id}.atac", sample: s.id, modality: 'atac', source: s.atac,
                                   metadata: s.metadata) }
        )

    // STEP 2: one AnnData file per assay
    // convert: the assays to rewrite, 3: S2.rna, S2.atac, S3.rna. A 10x input always; an AnnData one only to rename
    // its cells, so every assay with --barcode_delimiter.
    convert = assays.filter { a -> !isAnnData(a.source) || name_args }
    // converted: record(id, meta, adata), 3: S2.rna (S2.rna.h5ad), S2.atac, S3.rna. Each alias has its fixed
    // arguments; with --barcode_delimiter, they are followed by the cell naming, keyed by the assay's sample.
    converted = ADATA_CONVERT_RNA(
        convert.filter { a -> a.modality == 'rna' && !isAnnData(a.source) }
            .map { a -> record(id: a.id, meta: null, source: a.source, to: 'h5ad',
                               adata_convert_args: "--feature-type 'Gene Expression' --var-names gene_ids" +
                                   (name_args ? " --key '${a.sample}' ${name_args}" : ''),
                               output_prefix: a.id) }
    ).mix(
        ADATA_CONVERT_ATAC(
            convert.filter { a -> a.modality == 'atac' && !isAnnData(a.source) }
                .map { a -> record(id: a.id, meta: null, source: a.source, to: 'h5ad',
                                   adata_convert_args: '--feature-type Peaks' +
                                       (name_args ? " --key '${a.sample}' ${name_args}" : ''),
                                   output_prefix: a.id) }
        )
    ).mix(
        ADATA_CONVERT_RENAME(
            convert.filter { a -> isAnnData(a.source) }
                .map { a -> record(id: a.id, meta: null, source: a.source, to: 'h5ad',
                                   adata_convert_args: "--key '${a.sample}' ${name_args}", output_prefix: a.id) }
        )
    )
    // stored: record(id, sample, modality, adata, metadata, produced), 6. The AnnData inputs used as they are
    // (S1.rna, S1.atac, pbmc.rna: produced false), and the converted assays joined back by id (produced true).
    stored = assays.filter { a -> isAnnData(a.source) && !name_args }
        .map { a -> record(id: a.id, sample: a.sample, modality: a.modality, adata: a.source, metadata: a.metadata,
                           produced: false) }
        .mix(
            convert.join(converted, by: 'id')
                .map { a -> record(id: a.id, sample: a.sample, modality: a.modality, adata: a.adata,
                                   metadata: a.metadata, produced: true) }
        )

    // STEP 3: the metadata CSVs into obs
    // attach: the assays with a metadata file, 2: S1.rna, S1.atac (/data/S1/cells.csv)
    attach = stored.filter { st -> st.metadata }
    // attached: record(id, meta, adata), 2: S1.rna (S1.rna.h5ad), S1.atac. A CSV with a sample_id column gives
    // only this sample's rows.
    attached = ADATA_ATTACHOBS(
        attach.map { st -> record(id: st.id, meta: null, adata: st.adata, metadata: st.metadata,
                                  sample_id: st.sample, adata_attachobs_args: attach_args, output_prefix: st.id) }
    )
    // ready: record(id, sample, modality, adata, metadata, produced), 6. The assays without metadata as they are,
    // and the attached ones joined back by id: the right side's adata, the rewritten file, wins (produced true).
    ready = stored.filter { st -> !st.metadata }
        .mix(
            attach.join(attached, by: 'id')
                .map { st -> record(id: st.id, sample: st.sample, modality: st.modality, adata: st.adata,
                                    metadata: st.metadata, produced: true) }
        )

    emit:
    // Channel<Assay>, 6: S1.rna, S1.atac, S2.rna, S2.atac, S3.rna, pbmc.rna
    assays: Channel<Assay> = ready.map { st -> record(id: st.id, sample: st.sample, modality: st.modality,
                                                      adata: st.adata, produced: st.produced) }
}

// Whether a file is AnnData already: an .h5ad file or a .zarr store. Everything else is a 10x input.
//   isAnnData(/data/S1/gex.h5ad)                       -> true
//   isAnnData(/data/S2/filtered_feature_bc_matrix.h5)  -> false   a 10x .h5 file
//   isAnnData(/data/S3/filtered_feature_bc_matrix)     -> false   a 10x mtx folder
def isAnnData(path: Path) -> Boolean {
    return path.name.endsWith('.h5ad') || path.name.endsWith('.zarr')
}
