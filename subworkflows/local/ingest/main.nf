nextflow.enable.types = true

include { ADATA_CONVERT } from '../../../modules/cellgeni/adata/convert'
include { ADATA_ATTACHOBS } from '../../../modules/cellgeni/adata/attachobs'
include { Sample; Assay } from '../../../workflows/types'

/*
 * INGEST: the samples, as one AnnData per modality of each sample (an assay).
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/flow.md
 *
 * Overview
 *   inputs   samples            one per sample id (Sample): the files the samplesheet names for it
 *            cell_metadata      --cell_metadata: a cell-metadata CSV for every sample, or null
 *            barcode_delimiter  --barcode_delimiter: when set, cells are renamed <barcode><delimiter><sample>
 *            attach_args        ADATA_ATTACHOBS's arguments, built in main.nf
 *   STEP 1   one assay per sample and modality: the file to read and the metadata to attach
 *   STEP 2   ADATA_CONVERT    once per 10x assay (an .h5 file or an mtx folder): an .h5ad. AnnData inputs (.h5ad,
 *                             .zarr) are used as they are
 *   STEP 3   ADATA_ATTACHOBS  once per assay with a metadata file (the sample's own, else --cell_metadata), or once
 *                             per assay when --barcode_delimiter is set: annotation columns into obs, renamed cells
 *   output   assays             one per sample and modality (Assay)
 *
 * A sample is ingested once however many datasets it belongs to; DATASETS then passes on, pools or splits the
 * assays. `produced` marks the objects this subworkflow wrote: main.nf publishes those, and only records the path of
 * an input used as it is.
 *
 * Example values below: examples/samplesheet.csv, without --cell_metadata and --barcode_delimiter. The 4 samples
 * give 6 assays, of which STEP 2 converts 3 and STEP 3 rewrites 2:
 *
 *   assay     input                                      STEP 2   STEP 3     adata                       produced
 *   S1.rna    /data/S1/gex.h5ad                          -        cells.csv  S1.rna.h5ad                 true
 *   S1.atac   /data/S1/atac.h5ad                         -        cells.csv  S1.atac.h5ad                true
 *   S2.rna    /data/S2/filtered_feature_bc_matrix.h5     convert  -          S2.rna.h5ad                 true
 *   S2.atac   /data/S2/filtered_feature_bc_matrix.h5     convert  -          S2.atac.h5ad                true
 *   S3.rna    /data/S3/filtered_feature_bc_matrix (mtx)  convert  -          S3.rna.h5ad                 true
 *   pbmc.rna  /data/pbmc/all_donors.h5ad                 -        -          /data/pbmc/all_donors.h5ad  false
 */
workflow INGEST {
    take:
    // samples: one per sample id (4: S1, S2, S3, pbmc), from main.nf: every file any of the sample's rows names
    //   field     type     what it is                                         example
    //   id        String   the samplesheet's id                               'S1'
    //   dataset   String   the id again (main.nf); not read here              'S1'
    //   rna       Path?    the RNA object: .h5ad, .zarr, 10x .h5 or mtx folder /data/S1/gex.h5ad
    //   atac      Path?    the ATAC object, in the same formats               /data/S1/atac.h5ad
    //   metadata  Path?    the sample's own cell-metadata CSV                 /data/S1/cells.csv
    //   split_by  String?  null (main.nf); not read here                      null
    samples: Channel<Sample>
    // cell_metadata: --cell_metadata, one CSV for every sample (its sample_id column picks each sample's rows), or
    // null. A sample's own metadata file replaces it.                         example: null
    cell_metadata: Path?
    // barcode_delimiter: --barcode_delimiter, or null. When set, every assay goes through ADATA_ATTACHOBS, which
    // renames its cells <barcode><delimiter><sample> so that pooled samples cannot share cell names.  example: null
    barcode_delimiter: String?
    // attach_args: ADATA_ATTACHOBS's arguments, built in main.nf from --barcode_delimiter (with --batch_key as the
    // sample column), --barcode_column and --allow_dtype_change.              example: '' (none of them given)
    attach_args: String

    main:
    // STEP 1: one assay per sample and modality
    //
    // unique: one per sample (4)
    //   map     keep the four fields ingesting reads: record(id, rna, atac, metadata)
    //   unique  a sample listed in several datasets would come once per dataset: keep one. main.nf already gives one
    //           item per sample id, so nothing is dropped on the example (4 -> 4)
    unique = samples.map { s -> record(id: s.id, rna: s.rna, atac: s.atac, metadata: s.metadata) }.unique()
    // rna: one per sample with an RNA file (4: S1, S2, S3, pbmc)
    //   filter  keep the samples with an rna file
    //   map     one assay record per sample:
    //     field     type    from                          example
    //     id        String  "${s.id}.rna"                 'S2.rna'
    //     sample    String  s.id                          'S2'
    //     modality  String  'rna'
    //     source    Path    s.rna                         /data/S2/filtered_feature_bc_matrix.h5
    //     metadata  Path?   s.metadata ?: cell_metadata   null (S1.rna: /data/S1/cells.csv)
    rna = unique.filter { s -> s.rna }
        .map { s -> record(id: "${s.id}.rna", sample: s.id, modality: 'rna', source: s.rna,
                           metadata: s.metadata ?: cell_metadata) }
    // atac: one per sample with an ATAC file (2: S1, S2). The same record, with modality 'atac' and source s.atac:
    //   S2.atac's source is the same .h5 file as S2.rna's (a Cell Ranger ARC file holds both modalities)
    atac = unique.filter { s -> s.atac }
        .map { s -> record(id: "${s.id}.atac", sample: s.id, modality: 'atac', source: s.atac,
                           metadata: s.metadata ?: cell_metadata) }
    // assays: both modalities in one channel (4 + 2 = 6), each item as it arrives: record(id, sample, modality,
    // source, metadata)
    assays = rna.mix(atac)

    // STEP 2: ADATA_CONVERT, once per 10x assay
    //
    // tenx: the assays whose source is not AnnData: a 10x .h5 file or mtx folder (3: S2.rna, S2.atac, S3.rna)
    //   filter  keep the sources isAnnData (below) says are not .h5ad or .zarr
    tenx = assays.filter { a -> !isAnnData(a.source) }
    // ADATA_CONVERT input: one per 10x assay
    //   map  into the module's input record:
    //     field               type     from                               example
    //     id                  String   a.id                               'S2.rna'
    //     meta                Record?  null: the task depends on nothing else
    //     source              Path     a.source                           /data/S2/filtered_feature_bc_matrix.h5
    //     adata_convert_args  String?  convertArgs(a.modality, a.source)  "--feature-type 'Gene Expression'
    //                                                                      --var-names gene_symbols --make-unique"
    //     output_prefix       String?  a.id                               names the output file
    // converted (ADATA_CONVERT output): one per 10x assay
    //   field  type     example
    //   id     String   'S2.rna'
    //   meta   Record?  null, as given
    //   adata  Path     S2.rna.h5ad
    converted = ADATA_CONVERT(
        tenx.map { a -> record(id: a.id, meta: null, source: a.source, adata_convert_args: convertArgs(a.modality, a.source),
                               output_prefix: a.id) }
    )
    // stored: one per assay (3 + 3 = 6), each now an AnnData file
    //   filter  the AnnData assays (3: S1.rna, S1.atac, pbmc.rna)
    //   map     record(id, sample, modality, adata: a.source, metadata, produced: false): the input, used as it is
    //   mix     with the converted assays (3), made by:
    //     join  add ADATA_CONVERT's output to each 10x assay, matching `id` (one to one): record(id, sample,
    //           modality, source, metadata, meta, adata)
    //     map   record(id, sample, modality, adata: a.adata, metadata, produced: true)
    //   field     type     from                                     example (S2.rna; S1.rna)
    //   id        String   a.id                                     'S2.rna'; 'S1.rna'
    //   sample    String   a.sample                                 'S2'; 'S1'
    //   modality  String   a.modality                               'rna'
    //   adata     Path     the source, or ADATA_CONVERT's adata     S2.rna.h5ad; /data/S1/gex.h5ad
    //   metadata  Path?    a.metadata                               null; /data/S1/cells.csv
    //   produced  Boolean  false for the source, true when converted  true; false
    stored = assays.filter { a -> isAnnData(a.source) }
        .map { a -> record(id: a.id, sample: a.sample, modality: a.modality, adata: a.source, metadata: a.metadata,
                           produced: false) }
        .mix(
            tenx.join(converted, by: 'id')
                .map { a -> record(id: a.id, sample: a.sample, modality: a.modality, adata: a.adata,
                                   metadata: a.metadata, produced: true) }
        )

    // STEP 3: ADATA_ATTACHOBS, once per assay with a metadata file, or once per assay with --barcode_delimiter
    //
    // attach: the assays to rewrite (2: S1.rna, S1.atac)
    //   filter  keep the assays with a metadata file; every assay when barcode_delimiter is set
    attach = stored.filter { st -> st.metadata || barcode_delimiter }
    // ADATA_ATTACHOBS input: one per assay to rewrite
    //   map  into the module's input record:
    //     field                 type     from          example
    //     id                    String   st.id         'S1.rna'
    //     meta                  Record?  null: the task depends on nothing else
    //     adata                 Path     st.adata      /data/S1/gex.h5ad
    //     metadata              Path?    st.metadata   /data/S1/cells.csv (null when only renaming cells)
    //     sample_id             String?  st.sample     'S1': picks the CSV's rows by sample_id; the cell-name suffix
    //     adata_attachobs_args  String?  attach_args   ''
    //     output_prefix         String?  st.id         names the output file
    // attached (ADATA_ATTACHOBS output): one per assay rewritten
    //   field  type     example
    //   id     String   'S1.rna'
    //   meta   Record?  null, as given
    //   adata  Path     S1.rna.h5ad: obs has the CSV's columns, and cells without a row are dropped
    attached = ADATA_ATTACHOBS(
        attach.map { st -> record(id: st.id, meta: null, adata: st.adata, metadata: st.metadata, sample_id: st.sample,
                                  adata_attachobs_args: attach_args, output_prefix: st.id) }
    )
    // ready: one per assay (4 + 2 = 6), each in its final form
    //   filter  the assays not rewritten (4: S2.rna, S2.atac, S3.rna, pbmc.rna), as they are
    //   mix     with the rewritten assays (2), made by:
    //     join  add ADATA_ATTACHOBS's output to each, matching `id` (one to one). Both sides have `adata`, and the
    //           right side wins, so adata becomes the rewritten file: record(id, sample, modality, adata, metadata,
    //           produced, meta)
    //     map   record(id, sample, modality, adata: st.adata, metadata, produced: true)
    //   fields as in stored; S1.rna is now adata S1.rna.h5ad, produced true
    ready = stored.filter { st -> !(st.metadata || barcode_delimiter) }
        .mix(
            attach.join(attached, by: 'id')
                .map { st -> record(id: st.id, sample: st.sample, modality: st.modality, adata: st.adata,
                                    metadata: st.metadata, produced: true) }
        )

    emit:
    // assays: one per sample and modality (6), from ready without metadata (attached by now, if any)
    //   field     type     what it is                                     example (S2.rna; S1.rna; pbmc.rna)
    //   id        String   <sample>.<modality>                            'S2.rna'
    //   sample    String   the sample's id                                'S2'
    //   modality  String   'rna' or 'atac'                                'rna'
    //   adata     Path     the AnnData file                               S2.rna.h5ad; S1.rna.h5ad;
    //                                                                     /data/pbmc/all_donors.h5ad
    //   produced  Boolean  written here (converted or rewritten), or not  true; true; false
    assays: Channel<Assay> = ready.map { st -> record(id: st.id, sample: st.sample, modality: st.modality,
                                                      adata: st.adata, produced: st.produced) }
}

// Whether a file is AnnData already: an .h5ad file or a .zarr store. Everything else goes through ADATA_CONVERT.
//   isAnnData(/data/S1/gex.h5ad)                       -> true
//   isAnnData(/data/S2/filtered_feature_bc_matrix.h5)  -> false   a 10x .h5 file
//   isAnnData(/data/S3/filtered_feature_bc_matrix)     -> false   a 10x mtx folder
def isAnnData(path: Path) -> Boolean {
    return path.name.endsWith('.h5ad') || path.name.endsWith('.zarr')
}

// --feature-type for the 10x inputs adata-cli takes it for: any .h5, and an mtx folder with a features.tsv (not a
// three-column genes.tsv, whose third column adata-cli does not read). RNA var names are gene symbols, made unique.
// A Cell Ranger ARC .h5 holds genes and peaks: the feature type keeps the modality's own.
//   convertArgs('rna', /data/S2/filtered_feature_bc_matrix.h5)
//     -> "--feature-type 'Gene Expression' --var-names gene_symbols --make-unique"
//   convertArgs('atac', /data/S2/filtered_feature_bc_matrix.h5)  -> "--feature-type 'Peaks' "
//   convertArgs('rna', /data/S3/filtered_feature_bc_matrix)      -> as for S2's RNA: the folder has features.tsv.gz
//   convertArgs('rna', <mtx folder with genes.tsv>)               -> '--var-names gene_symbols --make-unique'
def convertArgs(modality: String, source: Path) -> String {
    def typed = source.isDirectory()
        ? source.resolve('features.tsv.gz').exists() || source.resolve('features.tsv').exists()
        : source.name.endsWith('.h5')
    def featureType = modality == 'atac' ? 'Peaks' : 'Gene Expression'
    return (typed ? "--feature-type '${featureType}' " : '') + (modality == 'rna' ? '--var-names gene_symbols --make-unique' : '')
}
