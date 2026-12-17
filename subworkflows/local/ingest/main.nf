nextflow.enable.types = true

include { ADATA_CONVERT as ADATA_CONVERT_GEX } from '../../../modules/cellgeni/adata/convert'
include { ADATA_CONVERT as ADATA_CONVERT_ATAC } from '../../../modules/cellgeni/adata/convert'
include { ADATA_CONVERT as ADATA_CONVERT_RENAME } from '../../../modules/cellgeni/adata/convert'
include { ADATA_ATTACHOBS } from '../../../modules/cellgeni/adata/attachobs'
include { Member; Assay } from '../../../workflows/types'

/*
 * INGEST: each sample's file of each modality, as one AnnData file (an assay), once however many datasets the
 * sample is in.
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/developers/flow.md
 *
 *   STEP 1   one assay per sample and modality
 *   STEP 2   ADATA_CONVERT_GEX, _ATAC  a 10x input (.h5 file or mtx folder) into an .h5ad of the modality's
 *                                     features; RNA features are named by gene id
 *            ADATA_CONVERT_RENAME     with --barcode_delimiter, an AnnData input too, only to rename its cells
 *            With --barcode_delimiter, every assay's cells are named <barcode><delimiter><sample>, with the original
 *            names in obs --original_names_key (original_obs_names). The --batch_key column is added later, when
 *            DATASETS pools samples.
 *   STEP 3   ADATA_ATTACHOBS          a sample's metadata CSV into obs; cells without a row are dropped
 *
 * Running example: examples/samplesheet.csv, without --barcode_delimiter. Its 11 members are 6 assays, of which
 * STEP 2 converts 3 (S2.gex, S2.atac, S3.gex) and STEP 3 rewrites 2 (S1.gex, S1.atac); pbmc.gex is used as it is.
 */
workflow INGEST {
    take:
    members: Channel<Member>  // 11: one per samplesheet row and modality, e.g. atlas.gex's S1.gex
    name_args: String         // '' (no --barcode_delimiter): ADATA_CONVERT's cell naming, less the sample's --key,
                              // e.g. "--index-unique '_' --keep-obs-names 'original_obs_names'"
    attach_args: String       // '': ADATA_ATTACHOBS's --on, the obs column matched to the metadata barcodes

    main:
    // STEP 1: one assay per sample and modality
    // assays: record(id, sample, modality, source, metadata), 6, e.g. S1.gex. A sample in several datasets gives
    // the same record once per dataset (main.nf checks that its rows name the same files): keep one.
    assays = members
        .map { m ->
            record(id: m.assay, sample: m.sample, modality: m.modality, source: m.source, metadata: m.metadata)
        }
        .unique()

    // STEP 2: one AnnData file per assay
    // convert: the assays to rewrite, 3: S2.gex, S2.atac, S3.gex. A 10x input always; an AnnData one only to rename
    // its cells, so every assay with --barcode_delimiter.
    convert = assays.filter { a -> !isAnnData(a.source) || name_args }
    // converted: record(id, meta, adata), 3: S2.gex (S2.gex.h5ad), S2.atac, S3.gex. Each alias has its fixed
    // arguments; with --barcode_delimiter, they are followed by the cell naming, keyed by the assay's sample.
    converted = ADATA_CONVERT_GEX(
        convert.filter { a -> a.modality == 'gex' && !isAnnData(a.source) }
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
    // stored: record(id, sample, adata, metadata), 6, e.g. S1.gex. The AnnData inputs used as they are (S1.gex,
    // S1.atac, pbmc.gex), and the converted assays with their new file, joined back by id.
    stored = assays.filter { a -> isAnnData(a.source) && !name_args }
        .map { a -> record(id: a.id, sample: a.sample, adata: a.source, metadata: a.metadata) }
        .mix(
            convert.join(converted, by: 'id')
                .map { a -> record(id: a.id, sample: a.sample, adata: a.adata, metadata: a.metadata) }
        )

    // STEP 3: the metadata CSVs into obs
    // attach: the assays with a metadata file, 2: S1.gex, S1.atac (/data/S1/cells.csv)
    attach = stored.filter { st -> st.metadata }
    // attached: record(id, meta, adata), 2: S1.gex (S1.gex.h5ad), S1.atac. A CSV with a sample_id column gives
    // only this sample's rows.
    attached = ADATA_ATTACHOBS(
        attach.map { st -> record(id: st.id, meta: null, adata: st.adata, metadata: st.metadata,
                                  sample_id: st.sample, adata_attachobs_args: attach_args, output_prefix: st.id) }
    )

    emit:
    // Channel<Assay>, 6, e.g. S1.gex: the assays without metadata as they are, and the attached ones, whose file the
    // join replaces with the rewritten one
    assays: Channel<Assay> = stored.filter { st -> !st.metadata }
        .map { st -> record(id: st.id, adata: st.adata) }
        .mix(attach.join(attached, by: 'id').map { st -> record(id: st.id, adata: st.adata) })
}

// Whether a file is AnnData already: an .h5ad file or a .zarr store. Everything else is a 10x input.
//   isAnnData(/data/S1/gex.h5ad)                       -> true
//   isAnnData(/data/S2/filtered_feature_bc_matrix.h5)  -> false   a 10x .h5 file
//   isAnnData(/data/S3/filtered_feature_bc_matrix)     -> false   a 10x mtx folder
def isAnnData(path: Path) -> Boolean {
    return path.name.endsWith('.h5ad') || path.name.endsWith('.zarr')
}
