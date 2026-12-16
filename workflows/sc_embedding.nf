nextflow.enable.types = true

include { INGEST } from '../subworkflows/local/ingest'
include { DATASETS } from '../subworkflows/local/datasets'
include { EMBED_RNA } from '../subworkflows/local/embed_rna'
include { EMBED_ATAC } from '../subworkflows/local/embed_atac'
include { VISUALISE } from '../subworkflows/local/visualise'
include { EVALUATE } from '../subworkflows/local/evaluate'
include { ANNDATA_ASSEMBLE } from '../modules/cellgeni/anndata/assemble'
include { Sample; Dataset; Run; RunCount; Embedding; Umap; Plots; Scores; ScoreTable; Assembled } from './types'
include { matchesAny } from './routes'

/*
 * SC_EMBEDDING: everything below main.nf. Ingest every sample once, build the datasets (single samples, pooled
 * samples, split objects), give each dataset the run specs that apply to it, compute the embeddings, then optionally
 * plot them, score them and assemble one object per dataset (docs/architecture.md, "Pipeline flow").
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/flow.md
 *
 * Overview
 *   inputs   samples    one per sample id (Sample)
 *            groups     the datasets to build, one per dataset name and modality (a value: List<Map>)
 *            specs      the run specs, one per run name (a value: List<Map>)
 *            baselines  modality -> the run scib-metrics compares every run against (a value)
 *            the rest   settings and tool arguments (values)
 *   STEP 1   INGEST            one AnnData per sample and modality (Assay)
 *   STEP 2   DATASETS          one per dataset: a sample's object, pooled samples or a split part, inspected (Dataset)
 *   STEP 3   runs, sizes       every dataset with each spec that applies to it (Run), and how many (RunCount)
 *   STEP 4   EMBED_RNA, EMBED_ATAC   one embedding per run (Embedding)
 *   STEP 5   VISUALISE         --plot: one UMAP per run (Umap), the figures of each dataset (Plots)
 *            EVALUATE          --scib: scores per run (Scores), one table per dataset (ScoreTable)
 *            ANNDATA_ASSEMBLE  --assemble: one object per dataset with every embedding and UMAP (Assembled)
 *   output   the channels of steps 2 to 5, which main.nf publishes
 *
 * Example values below: examples/samplesheet.csv with examples/runs.yml, run with --scib --label_key celltype
 * --assemble, where pbmc has two donors (D1, D2). On that example:
 *   samples 4 -> assays 6 -> datasets 9 -> runs 36 (32 RNA, 4 ATAC) -> embeddings 36
 *   -> umaps 36, plots 9, scores 7, tables 2, assembled 9
 *
 *   dataset                    batches  runs                                        scored
 *   S1.rna, S2.rna, S3.rna     1        pca, pca_grid-01 ... pca_grid-04 (5 each)   no: a single batch
 *   atlas.rna                  3        the same 5                                  yes
 *   pbmc.D1.rna, pbmc.D2.rna   1        the same 5 and pca_scaled (6 each)          no
 *   S1.atac, S2.atac           1        lsi (1 each)                                no
 *   atlas.atac                 2        lsi, spectral                               yes
 */
workflow SC_EMBEDDING {
    take:
    // samples: one per sample id (4: S1, S2, S3, pbmc), from main.nf. INGEST reads id and the three files.
    //   field     type     what it is                                             example
    //   id        String   the samplesheet's id                                   'S1'
    //   dataset   String   = id; the datasets come from `groups`                  'S1'
    //   rna       Path?    RNA input: .h5ad, .zarr, 10x .h5 file or mtx folder    /data/S1/gex.h5ad
    //   atac      Path?    ATAC input, the same formats                           /data/S1/atac.h5ad
    //   metadata  Path?    the sample's cell metadata CSV                         /data/S1/cells.csv
    //   split_by  String?  null; `groups` carries the split column                null
    samples: Channel<Sample>
    // groups: the datasets to build, one map per dataset name and modality (8), from main.nf's datasetGroups. A
    // value, not a channel: DATASETS reads the whole list for every assay.
    //   key       type          what it is                                   example
    //   name      String        the samplesheet's dataset name               'atlas'
    //   modality  String                                                     'rna'
    //   samples   List<String>  its samples, in samplesheet order            ['S1', 'S2', 'S3']
    //   split_by  String?       an obs column to cut the object by           null ('donor' in pbmc's group)
    groups: List<Map>
    // specs: the run specs, one map per run name (8: pca, pca_grid-01 ... -04, pca_scaled, lsi, spectral), from
    // main.nf's runSpecs (buildSpecs in workflows/routes.nf). A value: runsFor reads the whole list per dataset.
    //   key       type                 what it is                             example
    //   route     String                                                      'rna:pca'
    //   run       String               the run's name                         'pca_grid-01'
    //   datasets  List<String>         glob patterns of dataset names         [] (every dataset); ['pbmc.*']
    //   steps     List<String>         the route's steps, in order            ['preprocess', 'pca']
    //   modality  String                                                      'rna'
    //   params    Map<String, String>  every parameter the route reads        [hvg_n_top_genes: '2000',
    //                                                                          pca_n_comps: '30', ...]
    //   tasks     Map<String, String>  step -> task name                      [preprocess: 'preprocess-01',
    //                                                                          pca: 'pca-02']
    specs: List<Map>
    // baselines: modality -> the run whose embedding scib-metrics' pcr_comparison compares every run against (main.nf's
    // baselineNames): [rna: 'pca', atac: 'lsi']
    baselines: Map<String, String>
    // Settings and tool arguments, resolved by main.nf from the parameters (values on the running example):
    //   cell_metadata      Path?     null           one cell metadata CSV for every sample without its own
    //   barcode_delimiter  String?   null           set: barcodes become <barcode><delimiter><sample>
    //   attach_args        String    ''             ADATA_ATTACHOBS's arguments
    //   concat_args        String    '--join outer' ADATA_CONCAT's arguments
    //   batch_key          String    'sample'       the obs column with the batch (pooled datasets: the sample)
    //   label_key          String?   'celltype'     the obs column with the cell labels
    //   plot               Boolean   true           UMAPs and figures
    //   plot_color         String?   null           the obs columns to colour by; null: batch and label
    //   plot_args          String    "--dpi 150 --counts-key 'X'"
    //   umap_args          String    '--n-neighbors 15 --min-dist 0.5 --seed 0'
    //   umap_engine        String    'gpu'
    //   scib               Boolean   true           scib-metrics scores
    //   scib_args          String    "--batch-key 'sample' --label-key 'celltype' --fraction 1.0 --seed 0"
    //   scib_engine        String    'gpu'
    //   assemble           Boolean   true           one object per dataset with every embedding
    cell_metadata: Path?
    barcode_delimiter: String?
    attach_args: String
    concat_args: String
    batch_key: String
    label_key: String?
    plot: Boolean
    plot_color: String?
    plot_args: String
    umap_args: String
    umap_engine: String
    scib: Boolean
    scib_args: String
    scib_engine: String
    assemble: Boolean

    main:
    // STEP 1: INGEST. ingest: one Assay per sample and modality (6: S1.rna, S1.atac, S2.rna, S2.atac, S3.rna, pbmc.rna)
    //   field     type     what it is                                      example
    //   id        String   <sample>.<modality>                             'S1.rna'
    //   sample    String                                                   'S1'
    //   modality  String                                                   'rna'
    //   adata     Path     converted and/or with metadata attached         S1.rna.h5ad
    //   produced  Boolean  written by INGEST; false for an input as it is  true (pbmc.rna: false)
    ingest = INGEST(samples, cell_metadata, barcode_delimiter, attach_args)
    // inspect_args: ANNDATA_INSPECT's arguments, "--batch-key 'sample' --label-key 'celltype'" (no --label-key
    // without one)
    inspect_args = "--batch-key '${batch_key}'" + (label_key ? " --label-key '${label_key}'" : '')
    // STEP 2: DATASETS. datasets: one Dataset per dataset (9)
    //   field      type          what it is                                      example
    //   id         String        <name>.<modality>                               'atlas.rna'
    //   name       String        the dataset name; a split part's is <name>.<value>  'atlas' ('pbmc.D1')
    //   modality   String                                                        'rna'
    //   samples    List<String>  the samples in it                               ['S1', 'S2', 'S3']
    //   adata      Path          the counts object                               atlas.rna.h5ad
    //   produced   Boolean       written by the pipeline, or an input as it is   true
    //   n_obs      Integer       cells
    //   n_batches  Integer       values of the batch column (1 without it)       3
    //   nnz        Long          stored values in the count matrix: sizes memory
    //   summary    Path          ANNDATA_INSPECT's summary                       atlas.rna.inspect.json
    datasets = DATASETS(ingest, groups, batch_key, concat_args, inspect_args)

    // STEP 3: the runs of each dataset
    //
    // runs: one per run and dataset (9 datasets -> 36 runs)
    //   flatMap  each dataset with every spec of its modality whose `datasets` patterns match its name (runsFor,
    //            below): atlas.rna gets 5 runs, pbmc.D1.rna 6, atlas.atac 2
    //   field     type                 from                example
    //   id        String               <dataset>.<run>     'atlas.rna.pca_grid-01'
    //   run       String               s['run']            'pca_grid-01'
    //   dataset   String               d.id                'atlas.rna'
    //   modality  String               d.modality          'rna'
    //   route     String               s['route']          'rna:pca'
    //   steps     List<String>         s['steps']          ['preprocess', 'pca']
    //   tasks     Map<String, String>  s['tasks']          [preprocess: 'preprocess-01', pca: 'pca-02']
    //   params    Map<String, String>  s['params']         [hvg_n_top_genes: '2000', pca_n_comps: '30', ...]
    runs = datasets.flatMap { d -> runsFor(d, specs) }
    // sizes: one per dataset (9): how many runs it has. VISUALISE, EVALUATE and per_dataset below gather a
    // dataset's items as soon as that many have arrived.
    //   map  count the dataset's runs
    //   field    type     from                       example
    //   dataset  String   d.id                       'atlas.rna'
    //   n_runs   Integer  runsFor(d, specs).size()   5
    sizes = datasets.map { d -> record(dataset: d.id, n_runs: runsFor(d, specs).size()) }
    // STEP 4: the embeddings. Each modality's subworkflow gets its own runs and datasets:
    //   filter  runs by modality (32 RNA, 4 ATAC), datasets by modality (6 RNA, 3 ATAC)
    // rna, atac: one Embedding per run of that modality (32 and 4)
    rna = EMBED_RNA(runs.filter { r -> r.modality == 'rna' }, datasets.filter { d -> d.modality == 'rna' })
    atac = EMBED_ATAC(runs.filter { r -> r.modality == 'atac' }, datasets.filter { d -> d.modality == 'atac' })
    // embeddings: one per run and dataset (36)
    //   mix  both modalities in one channel
    //   field      type    what it is                            example
    //   id         String  <dataset>.<run>, as in runs           'atlas.rna.pca_grid-01'
    //   run        String                                        'pca_grid-01'
    //   dataset    String                                        'atlas.rna'
    //   modality   String                                        'rna'
    //   route      String                                        'rna:pca'
    //   task       String  the task that computed it             'atlas.rna.pca-02'
    //   key        String  its obsm key in the embedding file    'X_pca'
    //   embedding  Path    the slim object                       atlas.rna.pca-02.pca.h5ad
    //   summary    Path    the step's summary                    atlas.rna.pca-02.pca.json
    embeddings = rna.mix(atac)

    // STEP 5: figures, scores and assembled objects, each turned on by its flag. `filter { _e -> plot }` passes
    // every embedding when plot is true and none when it is false, so no task of that subworkflow starts.
    //
    // vis.umaps: one Umap per run (36): id, run, dataset, umap (atlas.rna.pca-02.umap.umap.h5ad)
    // vis.plots: one Plots per dataset (9): id, dataset, plots (atlas.rna's pca_grid-01.sample.png, ...)
    vis = VISUALISE(
        embeddings.filter { _e -> plot }, datasets, sizes, umap_args, umap_engine, plot_color, batch_key, label_key,
        plot_args
    )
    // ev.scores: one Scores per run on a dataset with two or more batches (7: atlas.rna's 5, atlas.atac's 2)
    // ev.tables: one ScoreTable per such dataset (2)
    ev = EVALUATE(embeddings.filter { _e -> scib }, datasets, sizes, baselines, scib_args, scib_engine)

    // One object per dataset with every run's embedding (obsm X_<run>) and UMAP (obsm X_umap_<run>)
    //
    // parts: the files to add to each dataset's object (36 embeddings + 36 UMAPs = 72; none without --assemble)
    //   filter  every embedding when assemble is true, none when it is false
    //   map     record(dataset, file, name: the run)
    //   mix     the UMAPs, filtered the same way, named X_umap_<run>
    //   field    type    from (embedding)  from (UMAP)      example (embedding; UMAP)
    //   dataset  String  e.dataset         u.dataset        'atlas.rna'
    //   file     Path    e.embedding       u.umap           atlas.rna.pca-02.pca.h5ad; atlas.rna.pca-02.umap.umap.h5ad
    //   name     String  e.run             'X_umap_<run>'   'pca_grid-01'; 'X_umap_pca_grid-01'
    parts = embeddings.filter { _e -> assemble }
        .map { e -> record(dataset: e.dataset, file: e.embedding, name: e.run) }
        .mix(vis.umaps.filter { _u -> assemble }
            .map { u -> record(dataset: u.dataset, file: u.umap, name: "X_umap_${u.run}") })
    // per_dataset: one per dataset (72 parts -> 9)
    //   join     add the dataset's n_runs from sizes, matching `dataset`: record(dataset, file, name, n_runs)
    //   map      tuple(dataset, group size, part). Each run gives its embedding, and its UMAP when figures are on, so
    //            the group size is n_runs, or twice that with --plot: 10 on atlas.rna
    //   groupBy  emits [dataset, Bag of its parts] as soon as the dataset has that many (it takes the group size
    //            from the tuple's middle)
    //   map      sort the parts by name, then one list of files and one of names in that order
    //   field    type          from                example
    //   dataset  String        group[0]            'atlas.rna'
    //   files    List<Path>    the parts' files    [atlas.rna.pca-01.umap.umap.h5ad, ..., atlas.rna.pca-04.pca.h5ad]
    //   names    List<String>  the parts' names    ['X_umap_pca', ..., 'X_umap_pca_grid-04', 'pca', ..., 'pca_grid-04']
    //                                              (capitals sort first)
    per_dataset = parts.join(sizes, by: 'dataset')
        .map { p -> tuple(p.dataset, p.n_runs * (plot ? 2 : 1), p) }
        .groupBy()
        .map { group ->
            def sorted = group[1].toSorted { p -> p.name }
            record(dataset: "${group[0]}", files: sorted.collect { p -> p.file }.toList(),
                   names: sorted.collect { p -> p.name }.toList())
        }
    // ANNDATA_ASSEMBLE input: one per dataset (9)
    //   map   on datasets: record(dataset: d.id, adata: d.adata)
    //   join  add the dataset's counts object, matching `dataset`: record(dataset, files, names, adata)
    //   map   into the module's input record:
    //     field                  type          from        example
    //     id                     String        p.dataset   'atlas.rna'
    //     meta                   Record?       null        memory goes by the file size (conf/modules.config)
    //     adata                  Path          p.adata     atlas.rna.h5ad
    //     embeddings             List<Path>    p.files     the 10 files of per_dataset
    //     names                  List<String>  p.names     obsm keys: X_<name>, or the name when it starts with X_
    //     anndata_assemble_args  String?       null
    //     output_prefix          String?       p.dataset   names the output file
    // ANNDATA_ASSEMBLE output: record(id, meta, assembled: atlas.rna.h5ad, the counts object with 10 more obsm keys)
    // assembled: one per dataset (9)
    //   map  record(id: a.id, dataset: a.id, assembled: a.assembled)
    //   field      type    example
    //   id         String  'atlas.rna'
    //   dataset    String  'atlas.rna'
    //   assembled  Path    atlas.rna.h5ad: main.nf publishes it as atlas.rna/atlas.rna.assembled.h5ad
    assembled = ANNDATA_ASSEMBLE(
        per_dataset.join(datasets.map { d -> record(dataset: d.id, adata: d.adata) }, by: 'dataset')
            .map { p -> record(id: p.dataset, meta: null, adata: p.adata, embeddings: p.files, names: p.names,
                               anndata_assemble_args: null, output_prefix: p.dataset) }
    ).map { a -> record(id: a.id, dataset: a.id, assembled: a.assembled) }

    emit:
    // Every channel main.nf publishes (counts on the running example). datasets, runs, embeddings and assembled are
    // described above; the others:
    //   umaps   Umap        36  one per run, empty without --plot
    //     id 'atlas.rna.pca_grid-01', run 'pca_grid-01', dataset 'atlas.rna', umap atlas.rna.pca-02.umap.umap.h5ad
    //   plots   Plots       9   one per dataset, empty without --plot
    //     id 'atlas.rna', dataset 'atlas.rna', plots [pca.sample.png, pca.celltype.png, ..., compare.celltype.png]
    //   scores  Scores      7   one per run on a dataset with two or more batches, empty without --scib
    //     id 'atlas.rna.pca_grid-01', run 'pca_grid-01', dataset 'atlas.rna', scores atlas.rna.pca_grid-01.scib.csv
    //   tables  ScoreTable  2   one per such dataset
    //     id 'atlas.rna', dataset 'atlas.rna', table atlas.rna.scib.csv, figure atlas.rna.scib.svg
    datasets: Channel<Dataset> = datasets
    runs: Channel<Run> = runs
    embeddings: Channel<Embedding> = embeddings
    umaps: Channel<Umap> = vis.umaps
    plots: Channel<Plots> = vis.plots
    scores: Channel<Scores> = ev.scores
    tables: Channel<ScoreTable> = ev.tables
    assembled: Channel<Assembled> = assembled
}

// The runs of one dataset: every spec of its modality whose `datasets` patterns match its name (an empty list
// matches every name), as Run records
//   runsFor(atlas.rna, specs)    ->  5 runs: atlas.rna.pca, atlas.rna.pca_grid-01 ... atlas.rna.pca_grid-04
//                                    (pca_scaled's ['pbmc.*'] does not match 'atlas'; lsi and spectral are ATAC)
//   runsFor(pbmc.D1.rna, specs)  ->  6 runs: the same 5, and pbmc.D1.rna.pca_scaled ('pbmc.*' matches 'pbmc.D1')
//   runsFor(atlas.atac, specs)   ->  2 runs: atlas.atac.lsi, atlas.atac.spectral (spectral's ['atlas'] matches)
def runsFor(d: Dataset, specs: List<Map>) -> List<Run> {
    return specs.findAll { s -> s['modality'] == d.modality && matchesAny(d.name, s['datasets'] as List) }
        .collect { s ->
            record(id: "${d.id}.${s['run']}", run: s['run'].toString(), dataset: d.id, modality: d.modality,
                   route: s['route'].toString(), steps: s['steps'] as List<String>,
                   tasks: s['tasks'] as Map<String, String>, params: s['params'] as Map<String, String>)
        }.toList()
}
