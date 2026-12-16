nextflow.enable.types = true

include { ADATA_CONCAT } from '../../../modules/cellgeni/adata/concat'
include { ADATA_SPLIT } from '../../../modules/cellgeni/adata/split'
include { ANNDATA_INSPECT } from '../../../modules/cellgeni/anndata/inspect'
include { Assay; Dataset } from '../../../workflows/types'

/*
 * DATASETS: the datasets embeddings are computed on (docs/architecture.md, "Inputs, datasets and batches"), made
 * from the ingested assays. `groups` lists them, one per dataset name and modality: the samples that make it up and,
 * for a single-row dataset, the obs column to split it by.
 *   - one sample, no split: the sample's ingested object, as it is
 *   - several samples: concatenated with adata-cli once every member is ingested; the batch column (`batch_key`)
 *     holds the row ids, unless every member already has that column
 *   - split: one dataset per value, named <dataset>.<value>
 * Every dataset is then inspected: its cell and batch counts decide which runs and scores apply to it.
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/flow.md
 *
 * Overview
 *   inputs   assays        one per sample and modality (Assay), from INGEST
 *            groups        one map per dataset name and modality (main.nf, datasetGroups): a value, not a channel
 *            batch_key     the obs column with each cell's batch; ADATA_CONCAT writes the sample ids into it
 *            concat_args   adata-cli concat's options
 *            inspect_args  ANNDATA_INSPECT's options: the batch and label columns to count
 *   STEP 1   one sample, no split: the assay's object is the dataset (no process)
 *   STEP 2   ADATA_CONCAT     once per pooled dataset, after every assay is in: the members' cells in one object
 *   STEP 3   ADATA_SPLIT      once per split dataset: one object per value of the split column
 *   STEP 4   ANNDATA_INSPECT  once per dataset of steps 1-3: its cells, batches and stored values
 *   output   datasets      one per dataset (Dataset)
 *
 * Example values below: examples/samplesheet.csv, whose 6 assays and 8 groups make 9 datasets (pbmc's donor column
 * is taken to hold two values, D1 and D2):
 *
 *   group: name modality [samples] split_by   step  datasets
 *   S1 rna [S1]                               1     S1.rna        (and S1.atac, S2.rna, S2.atac, S3.rna the same way)
 *   atlas rna [S1, S2, S3]                    2     atlas.rna
 *   atlas atac [S1, S2]                       2     atlas.atac    S3 has no ATAC file, so it is not a member
 *   pbmc rna [pbmc] donor                     3     pbmc.D1.rna, pbmc.D2.rna
 */
workflow DATASETS {
    take:
    // assays: one per sample and modality (6), from INGEST. A sample in several datasets is here once.
    //   field     type     what it is                                     example
    //   id        String   <sample>.<modality>                            'S1.rna'
    //   sample    String   the samplesheet's id                           'S1'
    //   modality  String                                                  'rna'
    //   adata     Path     the ingested object                            S1.rna.h5ad
    //   produced  Boolean  written by INGEST, or an input used as it is   true (pbmc.rna: false)
    assays: Channel<Assay>
    // groups: one map per dataset name and modality (8), from main.nf's datasetGroups. A value, not a channel.
    //   key       type          what it is                                          example
    //   name      String        the samplesheet's dataset (the row's id when empty)  'atlas'
    //   modality  String        a modality the rows have files for                  'rna'
    //   samples   List<String>  the rows with a file of that modality, in order     ['S1', 'S2', 'S3']
    //   split_by  String?       the obs column to cut a one-row dataset by          null (pbmc rna: 'donor')
    groups: List<Map>
    // batch_key: the obs column with each cell's batch, 'sample' by default (--batch_key)
    batch_key: String
    // concat_args: adata-cli concat's options, from --concat_join: '--join outer'
    concat_args: String
    // inspect_args: ANNDATA_INSPECT's options, built by SC_EMBEDDING: "--batch-key 'sample' --label-key 'celltype'"
    inspect_args: String

    main:
    // STEP 1: one sample, no split. The assay's object is the dataset as it is.
    //
    // single: one per one-sample dataset (6 assays -> 5 datasets)
    //   flatMap  each assay with every group of its modality whose samples are exactly [its sample] and that has no
    //            split_by, one record per group (S1.rna -> the group S1 rna; pbmc.rna -> none: its group splits)
    //     field     type          from                    example
    //     id        String        <g.name>.<a.modality>   'S1.rna'
    //     name      String        g.name                  'S1'
    //     modality  String        a.modality              'rna'
    //     samples   List<String>  [a.sample]              ['S1']
    //     adata     Path          a.adata                 S1.rna.h5ad
    //     produced  Boolean       a.produced              true
    //   The id comes from the group's name, not the sample's: a one-row dataset named `foo` is foo.rna.
    single = assays.flatMap { a ->
        groups.findAll { g -> g['modality'] == a.modality && g['samples'] == [a.sample] && !g['split_by'] }
            .collect { g -> record(id: "${g['name']}.${a.modality}", name: g['name'].toString(),
                                   modality: a.modality, samples: [a.sample], adata: a.adata, produced: a.produced) }
            .toList()
    }

    // STEP 2: ADATA_CONCAT, once per pooled dataset
    //
    // pooled_groups: the groups of more than one sample (atlas rna, atlas atac). A value, not a channel.
    // pooled_inputs: one per pooled dataset (2)
    //   collect  wait for every assay, then emit them all as one list (1 item): no pooled dataset starts before the
    //            last assay is ingested
    //   flatMap  one record per pooled group, its members looked up in that list by sample and modality, in the
    //            group's (samplesheet) order, so the order the assays arrived in does not matter:
    //     field     type          from                    example
    //     id        String        <g.name>.<g.modality>   'atlas.rna'
    //     name      String        g.name                  'atlas'
    //     modality  String        g.modality              'rna'
    //     keys      List<String>  the members' samples    ['S1', 'S2', 'S3']
    //     adatas    List<Path>    the members' objects    [S1.rna.h5ad, S2.rna.h5ad, S3.rna.h5ad]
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
    // ADATA_CONCAT input: one per pooled dataset
    //   map  into the module's input record:
    //     field              type          from          example
    //     id                 String        p.id          'atlas.rna'
    //     meta               Record?       null          the task depends on nothing but its inputs
    //     adatas             List<Path>    p.adatas      [S1.rna.h5ad, S2.rna.h5ad, S3.rna.h5ad]
    //     keys               List<String>  p.keys        ['S1', 'S2', 'S3']: each member's cells get its key
    //     label              String?       batch_key     'sample': the obs column the keys go into, unless every
    //                                                    member already has it (theirs is kept; a mix fails)
    //     adata_concat_args  String?       concat_args   '--join outer'
    //     output_prefix      String?       p.id          names the output file
    // concatenated (ADATA_CONCAT output): one per pooled dataset
    //   field  type     example
    //   id     String   'atlas.rna'
    //   meta   Record?  null, as given
    //   adata  Path     atlas.rna.h5ad: the members' cells in one object, obs 'sample' = S1, S2 or S3
    concatenated = ADATA_CONCAT(
        pooled_inputs.map { p -> record(id: p.id, meta: null, adatas: p.adatas, keys: p.keys, label: batch_key,
                                        adata_concat_args: concat_args, output_prefix: p.id) }
    )
    // pooled: one per pooled dataset (2)
    //   join  add ADATA_CONCAT's output to its input, matching `id`: record(id, name, modality, keys, adatas, meta,
    //         adata)
    //   map   into a dataset record with the fields of `single`:
    //     field     type          from         example
    //     id        String        p.id         'atlas.rna'
    //     name      String        p.name       'atlas'
    //     modality  String        p.modality   'rna'
    //     samples   List<String>  p.keys       ['S1', 'S2', 'S3']
    //     adata     Path          p.adata      atlas.rna.h5ad: the concatenated object (the members' are dropped)
    //     produced  Boolean       true         written by the pipeline
    pooled = pooled_inputs.join(concatenated, by: 'id')
        .map { p -> record(id: p.id, name: p.name, modality: p.modality, samples: p.keys, adata: p.adata,
                           produced: true) }

    // STEP 3: ADATA_SPLIT, once per split dataset
    //
    // split_inputs: one per split dataset (6 assays -> 1)
    //   flatMap  each assay with every group of its modality whose samples are exactly [its sample] and that has a
    //            split_by, one record per group (pbmc.rna -> the group pbmc rna; every other assay -> none):
    //     field     type    from                    example
    //     id        String  <g.name>.<a.modality>   'pbmc.rna'
    //     name      String  g.name                  'pbmc'
    //     modality  String  a.modality              'rna'
    //     sample    String  a.sample                'pbmc'
    //     adata     Path    a.adata                 /data/pbmc/all_donors.h5ad
    //     split_by  String  g.split_by              'donor'
    split_inputs = assays.flatMap { a ->
        groups.findAll { g -> g['modality'] == a.modality && g['samples'] == [a.sample] && g['split_by'] }
            .collect { g -> record(id: "${g['name']}.${a.modality}", name: g['name'].toString(),
                                   modality: a.modality, sample: a.sample, adata: a.adata,
                                   split_by: g['split_by'].toString()) }
            .toList()
    }
    // ADATA_SPLIT input: one per split dataset
    //   map  into the module's input record:
    //     field             type     from         example
    //     id                String   s.id         'pbmc.rna'
    //     meta              Record?  null
    //     adata             Path     s.adata      /data/pbmc/all_donors.h5ad
    //     split_by          String   s.split_by   'donor'
    //     adata_split_args  String?  null         users can add options with ext.args, e.g. --min-size 50
    //     output_prefix     String?  s.id         the folder the parts are written to
    // split (ADATA_SPLIT output): one per split dataset
    //   field     type       example
    //   id        String     'pbmc.rna'
    //   meta      Record?    null, as given
    //   parts     Set<Path>  [pbmc.rna/D1.h5ad, pbmc.rna/D2.h5ad]: one object per value (cells without one: NA.h5ad)
    //   manifest  Path       pbmc.rna/manifest.csv: each value and its file (not used here)
    split = ADATA_SPLIT(
        split_inputs.map { s -> record(id: s.id, meta: null, adata: s.adata, split_by: s.split_by,
                                       adata_split_args: null, output_prefix: s.id) }
    )
    // parts: one per value of the split column (1 split dataset -> 2 datasets)
    //   join     add ADATA_SPLIT's output to its input, matching `id`
    //   flatMap  one dataset record per part, named after the part's file (D1.h5ad -> pbmc.D1):
    //     field     type          from                           example
    //     id        String        <name>.<s.modality>            'pbmc.D1.rna'
    //     name      String        <s.name>.<the part's baseName>  'pbmc.D1'
    //     modality  String        s.modality                     'rna'
    //     samples   List<String>  [s.sample]                     ['pbmc']
    //     adata     Path          the part                       D1.h5ad
    //     produced  Boolean       true                           written by the pipeline
    parts = split_inputs.join(split, by: 'id').flatMap { s ->
        s.parts.collect { p ->
            def name = "${s.name}.${p.baseName}"
            record(id: "${name}.${s.modality}", name: name, modality: s.modality, samples: [s.sample],
                   adata: p, produced: true)
        }.toList()
    }

    // STEP 4: ANNDATA_INSPECT, once per dataset
    //
    // candidates: every dataset, with the fields of `single` (5 + 2 + 2 = 9)
    //   mix  single, pooled and parts, in the order their items arrive
    // ANNDATA_INSPECT input: one per dataset
    //   map  into the module's input record:
    //     field                 type     from           example
    //     id                    String   d.id           'atlas.rna'
    //     meta                  Record?  null           inspecting reads no matrix, so no memory to size
    //     adata                 Path     d.adata        atlas.rna.h5ad
    //     anndata_inspect_args  String?  inspect_args   "--batch-key 'sample' --label-key 'celltype'"
    //     output_prefix         String?  d.id           names the summary
    // inspected (ANNDATA_INSPECT output): one per dataset. The three counts are the text of a file each, so Strings
    // that end with a newline.
    //   field      type     example
    //   id         String   'atlas.rna'
    //   meta       Record?  null, as given
    //   summary    Path     atlas.rna.inspect.json: cells, features, stored values, batch and label value counts
    //   n_obs      String   the number of cells
    //   n_batches  String   '3\n': values of the batch column, 1 when the object has no such column
    //   nnz        String   the stored values of its largest matrix
    candidates = single.mix(pooled).mix(parts)
    inspected = ANNDATA_INSPECT(
        candidates.map { d -> record(id: d.id, meta: null, adata: d.adata, anndata_inspect_args: inspect_args,
                                     output_prefix: d.id) }
    )
    // datasets: one per dataset (9)
    //   join  add the inspection to each dataset, matching `id`: record(id, name, modality, samples, adata, produced,
    //         meta, summary, n_obs, n_batches, nnz)
    //   map   into a Dataset (below): the counts trimmed and read as numbers, meta dropped
    datasets = candidates.join(inspected, by: 'id')
        .map { d -> record(id: d.id, name: d.name, modality: d.modality, samples: d.samples, adata: d.adata,
                           produced: d.produced, n_obs: d.n_obs.trim().toInteger(),
                           n_batches: d.n_batches.trim().toInteger(), nnz: d.nnz.trim().toLong(), summary: d.summary) }

    emit:
    // datasets: one per dataset (9 in the example), in the order their inspections finish
    //   field      type          what it is                                            example
    //   id         String        <name>.<modality>                                     'atlas.rna'
    //   name       String        the dataset's name; a split part's is <name>.<value>  'atlas'
    //   modality   String                                                              'rna'
    //   samples    List<String>  the samples in it                                     ['S1', 'S2', 'S3']
    //   adata      Path          the counts object                                     atlas.rna.h5ad
    //   produced   Boolean       written by the pipeline, or an input used as it is    true
    //   n_obs      Integer       cells
    //   n_batches  Integer       values of the batch column (1 without one)            3
    //   nnz        Long          stored values of the largest matrix: sizes memory     (conf/modules.config)
    //   summary    Path          ANNDATA_INSPECT's summary                             atlas.rna.inspect.json
    datasets: Channel<Dataset> = datasets
}
