nextflow.enable.types = true

/*
 * nf-sc-embedding: cell embeddings of scRNA-seq, scATAC-seq and multiome AnnData, per sample or pooled, with
 * hyperparameter grids, UMAP and t-SNE figures and scib-metrics scores.
 * Design, contracts and roadmap: docs/developers/architecture.md
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/developers/flow.md
 *
 * Other pipelines include this workflow: its params block is the input (the samplesheet as a channel of Row
 * records, the runs sheet and the settings) and its publish section the output, one channel per entry.
 *
 *   STEP 1   members           one per samplesheet row and modality, once the rows pass the cross-row checks
 *   STEP 2   INGEST            one AnnData per sample and modality
 *   STEP 3   DATASETS          single samples, pooled samples and split parts, inspected; SHARED, the cells both
 *                              modalities of a multiome dataset share (--multiome_mode shared or all)
 *   STEP 4   runs              every dataset with each run of the runs sheet that applies to it
 *   STEP 5   EMBED_GEX, EMBED_ATAC   one embedding per run; INTEGRATE corrects those of the runs that integrate;
 *            EMBED_MULTIOME embeds both modalities of a shared folder together, from a gex and an atac run of it
 *   STEP 6   NEIGHBORS         the kNN graph of every embedding
 *   STEP 7   VISUALISE (--lowdim: UMAPs, t-SNEs and figures), EVALUATE (--scib: scib-metrics and the kNN agreement
 *            of each folder's runs),
 *            ASSEMBLE (the slim objects, listings and arrays, per folder; the objects of the shared cells; copies of
 *            the other counts objects with --assemble)
 *   STEP 8   REPORT_HTML (--report): one page with every folder's figures and scores, and the runs
 *
 * A launch can instead start from existing embeddings (--embeddings, the format of index/embeddings.csv, in place of
 * --input and --runs): FROM_EMBEDDINGS gives its datasets (STEP 3) and embeddings (STEP 5), and STEP 4 and 5 compute
 * only the scib baselines (with --scib), from the counts objects; STEP 6 and 7 are the same.
 *
 * Running example: examples/samplesheet.csv with examples/runs.yml, run with --multiome_mode all and --scib, where
 * pbmc has two donors (D1, D2) and S3 has no ATAC (so it is left out of atlas's shared cells): 7 rows -> 11 members ->
 * 6 assays -> 9 datasets on their own cells and 6 on shared cells (S1, S2, atlas) -> 55 runs (47 gex, 8 atac) and 4
 * scib baselines -> 55 embeddings -> 55 kNN graphs -> 55 UMAPs and 55 t-SNEs, 12 folders (units) with their figure
 * sets (one per method) and listings, 14 scored runs and 3 score tables, 9 slim objects of embeddings and 6 objects of
 * shared cells.
 *
 *   dataset                          folder           batches  runs                                       scored
 *   S1.gex, S2.gex                   samples/S1/gex   1        pca, pca_grid-01 ... pca_grid-04 (5 each)  no: a single
 *                                                                                                         batch
 *   S3.gex                           samples/S3       1        the same 5                                 no
 *   atlas.gex                        atlas/gex        3        the same 5                                 pca_baseline
 *   pbmc.D1.gex, pbmc.D2.gex         pbmc/D1          1        the same 5 and pca_scaled (6 each)         no
 *   S1.atac, S2.atac                 samples/S1/atac  1        lsi                                        no
 *   atlas.atac                       atlas/atac       2        lsi, spectral                              lsi_baseline
 *   S1.shared.gex, S1.shared.atac    samples/S1       1        the 5 gex runs and lsi (6 in the folder)   no
 *   atlas.shared.gex, .shared.atac   atlas            2        the 5 gex runs, lsi and spectral (7)       each
 *                                                                                                         modality's
 *
 * (S2's folders are samples/S2, as S1's; pbmc.D2.gex's is pbmc/D2.)
 */

include { paramsHelp; paramsSummaryLog; validateParameters } from 'plugin/nf-schema'
include { INGEST } from './subworkflows/local/ingest'
include { DATASETS } from './subworkflows/local/datasets'
include { SHARED } from './subworkflows/local/shared'
include { EMBED_GEX } from './subworkflows/local/embed_gex'
include { EMBED_ATAC } from './subworkflows/local/embed_atac'
include { INTEGRATE } from './subworkflows/local/integrate'
include { EMBED_MULTIOME } from './subworkflows/local/embed_multiome'
include { NEIGHBORS } from './subworkflows/local/neighbors'
include { VISUALISE } from './subworkflows/local/visualise'
include { EVALUATE } from './subworkflows/local/evaluate'
include { ASSEMBLE } from './subworkflows/local/assemble'
include { FROM_EMBEDDINGS } from './subworkflows/local/from_embeddings'
include { REPORT_HTML } from './modules/cellgeni/report/html'
include { baselineRuns; baselineSpecs; lowdimMethods; matchesAny; resolveEngine; runSpecs; spatialSteps } from './workflows/routes'
include { splicingSteps } from './workflows/routes'
include { Assembled; DatasetRow; EmbeddingInput; EmbeddingRow; Imported; Master; Member; Model; Plots } from './workflows/types'
include { ProcessedListing; ProcessedRow; Row; RunSpec; Scores; ScoreTable } from './workflows/types'

// PARAMETERS: documented in nextflow_schema.json. Parameters that only configuration uses (`outdir`, `publish_mode`
// and the Sanger GPU settings) are declared in nextflow.config.
params {
    // Input: the samplesheet, read with assets/schema_input.json (with the runs sheet); or the embeddings sheet, read
    // with assets/schema_embeddings.json, to start from existing embeddings
    input: Channel<Row>?
    embeddings: Channel<EmbeddingInput>?
    barcode_column: String = 'obs_names'
    barcode_delimiter: String?
    original_names_key: String = 'original_obs_names'
    concat_join: String = 'outer'
    gex_counts_key: String = 'X'
    atac_counts_key: String = 'X'
    batch_key: String = 'sample'
    label_key: String = 'celltype'
    multiome_mode: String = 'shared'
    // Spatial data: each cell's coordinates (an obsm key) and slice (an obs column: the cells of one slice share a
    // coordinate frame; a dataset without the column is one slice)
    spatial_key: String = 'spatial'
    slice_key: String = 'sample'
    // Each gene's spliced and unspliced counts (gex:bivi): elements of the counts object, X or layers/<name>, several
    // joined by commas summed (such as layers/unspliced,layers/ambiguous)
    spliced_key: String = 'layers/spliced'
    unspliced_key: String = 'layers/unspliced'

    // Runs (with --input)
    runs: Path?

    // Compute engine
    engine: String = 'auto'
    pca_engine: String?
    lsi_engine: String?
    spectral_engine: String?
    regress_engine: String?
    harmony_engine: String?
    scvi_engine: String?
    scanvi_engine: String?
    bivi_engine: String?
    peakvi_engine: String?
    multivi_engine: String?
    resolvi_engine: String?
    scviva_engine: String?
    neighbors_engine: String?
    umap_engine: String?
    tsne_engine: String?
    scib_engine: String?

    // gex: normalisation, highly variable genes, scaling (runs-sheet scale), PCA
    log1pnorm_target_sum: Float = 10000.0
    pearson_residuals_theta: Float = 100.0
    pearson_residuals_clip: Float?
    pflog_alpha: Float?
    hvg_flavor: String = 'seurat'
    hvg_n_top_genes: Integer = 5000
    hvg_batch_key: String?
    scale_by: String?
    scale_max_value: Float = 10.0
    pca_n_comps: Integer = 50

    // ATAC: accessible peaks, TF-IDF, LSI, spectral embedding
    accessible_n_features: Integer = 100000
    accessible_filter_lower_quantile: Float = 0.005
    accessible_filter_upper_quantile: Float = 0.005
    tfidf_scale_factor: Float = 10000.0
    lsi_n_comps: Integer = 50
    lsi_drop_first: Boolean = false
    spectral_n_comps: Integer = 50
    spectral_weighted_by_sd: Boolean = true
    seed: Integer = 4

    // Batch integration: Harmony (the runs sheet's integrate: harmony); its batch column defaults to --batch_key
    harmony_batch_key: String?
    harmony_theta: Float = 2.0
    harmony_max_iter: Integer = 10

    // Multiome: WNN, MOFA+ and the joint spectral embedding of a shared-cell folder's two modalities (the runs sheet's
    // multiome routes)
    wnn_n_comps: Integer = 30
    mofa_n_factors: Integer = 10
    multispectral_n_comps: Integer = 30
    multispectral_weighted_by_sd: Boolean = true

    // Generative models (scvi-tools): scVI and scANVI (gex), PeakVI (atac), MultiVI (multiome). Their batch columns
    // default to --batch_key, scANVI's labels to --label_key; unset sizes and epochs are scvi-tools' defaults.
    scvi_batch_key: String?
    scvi_categorical_covariate_keys: String?
    scvi_continuous_covariate_keys: String?
    scvi_n_latent: Integer = 10
    scvi_n_hidden: Integer = 128
    scvi_n_layers: Integer = 1
    scvi_dropout_rate: Float = 0.1
    scvi_gene_likelihood: String = 'zinb'
    scvi_max_epochs: Integer?
    scvi_batch_size: Integer = 128
    scvi_lr: Float = 0.001
    scanvi_label_key: String?
    scanvi_max_epochs: Integer?
    peakvi_batch_key: String?
    peakvi_n_hidden: Integer?
    peakvi_n_latent: Integer?
    peakvi_max_epochs: Integer = 500
    multivi_batch_key: String?
    multivi_n_hidden: Integer?
    multivi_n_latent: Integer?
    multivi_max_epochs: Integer = 500

    // biVI (gex:bivi): a model of each gene's spliced and unspliced counts (--spliced_key, --unspliced_key), its
    // transcription bursty, extrinsic or constitutive. Its batch column defaults to --batch_key; unset epochs are
    // scvi-tools' heuristic.
    bivi_mode: String = 'bursty'
    bivi_batch_key: String?
    bivi_n_latent: Integer = 10
    bivi_n_hidden: Integer = 128
    bivi_n_layers: Integer = 3
    bivi_dropout_rate: Float = 0.1
    bivi_max_epochs: Integer?
    bivi_batch_size: Integer = 128
    bivi_lr: Float = 0.001

    // Spatial embeddings (gex): ResolVI and scVIVA (scvi-tools), BANKSY (pybanksy). Their batch columns default to
    // --batch_key, scVIVA's labels to --label_key; unset sizes and epochs are the tools' defaults.
    resolvi_batch_key: String?
    resolvi_n_neighbors: Integer = 10
    resolvi_n_latent: Integer = 10
    resolvi_n_hidden: Integer = 32
    resolvi_n_layers: Integer = 2
    resolvi_dropout_rate: Float = 0.05
    resolvi_dispersion: String = 'gene'
    resolvi_gene_likelihood: String = 'nb'
    resolvi_max_epochs: Integer = 50
    resolvi_batch_size: Integer = 512
    resolvi_lr: Float = 0.003
    scviva_label_key: String?
    scviva_batch_key: String?
    scviva_k_nn: Integer = 20
    scviva_n_latent: Integer = 10
    scviva_n_hidden: Integer = 128
    scviva_n_layers: Integer = 1
    scviva_gene_likelihood: String = 'poisson'
    scviva_max_epochs: Integer?
    banksy_lambda: Float = 0.2
    banksy_k_geom: Integer = 15
    banksy_max_m: Integer = 1
    banksy_n_comps: Integer = 20

    // kNN graph of every embedding
    neighbors_n_neighbors: Integer = 15

    // Low-dimensional visualisation (UMAP, t-SNE) of every embedding, and figures
    lowdim: String = 'umap,tsne'
    plot_color_by: String?
    plot_dpi: Integer = 150
    umap_min_dist: Float = 0.5
    tsne_perplexity: Float = 30.0

    // scib-metrics
    scib: Boolean = false
    scib_fraction: Float = 1.0

    // Each dataset's counts object with every embedding (the slim object of embeddings is always written)
    assemble: Boolean = false

    // report.html: every folder's figures and scores, and the runs, on one self-contained page
    report: Boolean = true

    // --help, --help <param>, --helpFull
    help: String?
    helpFull: Boolean = false
}

// WORKFLOW
workflow {
    main:
    // Help, parameter checks and the parameter summary only when this pipeline is launched, not included
    if ("${moduleDir}" == "${projectDir}") {
        if (params.help || params.helpFull) {
            exit(0, paramsHelp(
                parameter: !params.help || params.help == 'true' ? null : params.help,
                beforeText: helpBefore(),
                command: 'nextflow run cellgeni/nf-sc-embedding --input samplesheet.csv --runs runs.yml'
            ))
        }
        validateParameters()
        log.info(paramsSummaryLog())
    }
    // One input: the samplesheet and the runs sheet, or the embeddings sheet
    if (params.embeddings != null && (params.input != null || params.runs != null)) {
        error('--embeddings starts from existing embeddings, so it takes neither --input nor --runs')
    }
    if (params.embeddings == null && (params.input == null || params.runs == null)) {
        error('Give --input and --runs to compute embeddings, or --embeddings to start from existing ones')
    }

    // The runs (workflows/routes.nf): 10 RunSpecs, one per run name, e.g. RunSpec(run: 'pca_grid-01', route:
    // 'gex:pca', modality: 'gex', datasets: [], steps: ['log1pnorm', 'hvg', 'pca'], params: [normalize: 'log1pnorm',
    // ..., hvg_n_top_genes: '2000', ...], tasks: [log1pnorm: 'log1pnorm', hvg: 'hvg-02', pca: 'pca-02']); from the
    // embeddings sheet, the baselines only (none without --scib). baselines: [gex: 'pca_baseline', atac:
    // 'lsi_baseline'].
    // defaults: every step parameter's pipeline-wide value (stepParams in workflows/routes.nf lists which step reads
    // which), the value a run takes when its runs-sheet entry leaves the parameter out; unset ones are left out
    def defaults = [
        gex_counts_key: params.gex_counts_key,
        log1pnorm_target_sum: params.log1pnorm_target_sum,
        pearson_residuals_theta: params.pearson_residuals_theta,
        pearson_residuals_clip: params.pearson_residuals_clip,
        pflog_alpha: params.pflog_alpha,
        hvg_flavor: params.hvg_flavor,
        hvg_n_top_genes: params.hvg_n_top_genes,
        hvg_batch_key: params.hvg_batch_key,
        scale_by: params.scale_by,
        scale_max_value: params.scale_max_value,
        pca_n_comps: params.pca_n_comps,
        pca_engine: params.pca_engine,
        atac_counts_key: params.atac_counts_key,
        tfidf_scale_factor: params.tfidf_scale_factor,
        lsi_n_comps: params.lsi_n_comps,
        lsi_drop_first: params.lsi_drop_first,
        lsi_engine: params.lsi_engine,
        accessible_n_features: params.accessible_n_features,
        accessible_filter_lower_quantile: params.accessible_filter_lower_quantile,
        accessible_filter_upper_quantile: params.accessible_filter_upper_quantile,
        spectral_n_comps: params.spectral_n_comps,
        spectral_weighted_by_sd: params.spectral_weighted_by_sd,
        spectral_engine: params.spectral_engine,
        regress_engine: params.regress_engine,
        harmony_batch_key: params.harmony_batch_key ?: params.batch_key,
        harmony_theta: params.harmony_theta,
        harmony_max_iter: params.harmony_max_iter,
        harmony_engine: params.harmony_engine,
        wnn_n_comps: params.wnn_n_comps,
        mofa_n_factors: params.mofa_n_factors,
        multispectral_n_comps: params.multispectral_n_comps,
        multispectral_weighted_by_sd: params.multispectral_weighted_by_sd,
        scvi_batch_key: params.scvi_batch_key ?: params.batch_key,
        scvi_categorical_covariate_keys: params.scvi_categorical_covariate_keys,
        scvi_continuous_covariate_keys: params.scvi_continuous_covariate_keys,
        scvi_n_latent: params.scvi_n_latent,
        scvi_n_hidden: params.scvi_n_hidden,
        scvi_n_layers: params.scvi_n_layers,
        scvi_dropout_rate: params.scvi_dropout_rate,
        scvi_gene_likelihood: params.scvi_gene_likelihood,
        scvi_max_epochs: params.scvi_max_epochs,
        scvi_batch_size: params.scvi_batch_size,
        scvi_lr: params.scvi_lr,
        scvi_engine: params.scvi_engine,
        scanvi_label_key: params.scanvi_label_key ?: params.label_key,
        scanvi_max_epochs: params.scanvi_max_epochs,
        scanvi_engine: params.scanvi_engine,
        spliced_key: params.spliced_key,
        unspliced_key: params.unspliced_key,
        bivi_mode: params.bivi_mode,
        bivi_batch_key: params.bivi_batch_key ?: params.batch_key,
        bivi_n_latent: params.bivi_n_latent,
        bivi_n_hidden: params.bivi_n_hidden,
        bivi_n_layers: params.bivi_n_layers,
        bivi_dropout_rate: params.bivi_dropout_rate,
        bivi_max_epochs: params.bivi_max_epochs,
        bivi_batch_size: params.bivi_batch_size,
        bivi_lr: params.bivi_lr,
        bivi_engine: params.bivi_engine,
        peakvi_batch_key: params.peakvi_batch_key ?: params.batch_key,
        peakvi_n_hidden: params.peakvi_n_hidden,
        peakvi_n_latent: params.peakvi_n_latent,
        peakvi_max_epochs: params.peakvi_max_epochs,
        peakvi_engine: params.peakvi_engine,
        multivi_batch_key: params.multivi_batch_key ?: params.batch_key,
        multivi_n_hidden: params.multivi_n_hidden,
        multivi_n_latent: params.multivi_n_latent,
        multivi_max_epochs: params.multivi_max_epochs,
        multivi_engine: params.multivi_engine,
        spatial_key: params.spatial_key,
        slice_key: params.slice_key,
        resolvi_batch_key: params.resolvi_batch_key ?: params.batch_key,
        resolvi_n_neighbors: params.resolvi_n_neighbors,
        resolvi_n_latent: params.resolvi_n_latent,
        resolvi_n_hidden: params.resolvi_n_hidden,
        resolvi_n_layers: params.resolvi_n_layers,
        resolvi_dropout_rate: params.resolvi_dropout_rate,
        resolvi_dispersion: params.resolvi_dispersion,
        resolvi_gene_likelihood: params.resolvi_gene_likelihood,
        resolvi_max_epochs: params.resolvi_max_epochs,
        resolvi_batch_size: params.resolvi_batch_size,
        resolvi_lr: params.resolvi_lr,
        resolvi_engine: params.resolvi_engine,
        scviva_label_key: params.scviva_label_key ?: params.label_key,
        scviva_batch_key: params.scviva_batch_key ?: params.batch_key,
        scviva_k_nn: params.scviva_k_nn,
        scviva_n_latent: params.scviva_n_latent,
        scviva_n_hidden: params.scviva_n_hidden,
        scviva_n_layers: params.scviva_n_layers,
        scviva_gene_likelihood: params.scviva_gene_likelihood,
        scviva_max_epochs: params.scviva_max_epochs,
        scviva_engine: params.scviva_engine,
        banksy_lambda: params.banksy_lambda,
        banksy_k_geom: params.banksy_k_geom,
        banksy_max_m: params.banksy_max_m,
        banksy_n_comps: params.banksy_n_comps,
        seed: params.seed,
    ]
    def specs = params.runs != null
        ? runSpecs(params.runs, params.scib, params.engine, defaults)
        : baselineSpecs(params.scib, params.engine, defaults)
    def baselines = baselineRuns()
    log.info(specsSummary(specs, baselines))

    // Tool arguments, from the parameters (values on the running example):
    //   name_args     ''                ADATA_CONVERT's cell naming, less the sample's --key: with --barcode_delimiter
    //                                   '_', "--index-unique '_' --keep-obs-names 'original_obs_names'"
    //   attach_args   ''                ADATA_ATTACHOBS: the obs column matched to the metadata barcodes, when not the
    //                                   cell names (--barcode_column, or --original_names_key, the original
    //                                   names, with --barcode_delimiter)
    //   concat_args   '--join outer'    ADATA_CONCAT
    //   inspect_args  "--batch-key 'sample' --label-key 'celltype' --spatial-key 'spatial'"   ANNDATA_INSPECT
    //   plot_args     "--dpi 150 --counts-key 'X'"   SCANPY_PLOTEMBEDDING
    //   spatial_args  "--spatial-key 'spatial' --slice-key 'sample'"   SCANPY_PLOTEMBEDDING, the first --lowdim method's
    //   scib_args     "--batch-key 'sample' --label-key 'celltype' --fraction 1.0 --seed 4"   SCIBMETRICS_BENCHMARK
    def name_args = params.barcode_delimiter
        ? "--index-unique '${params.barcode_delimiter}' --keep-obs-names '${params.original_names_key}'"
        : ''
    def attach_on = params.barcode_column != 'obs_names'
        ? params.barcode_column
        : (params.barcode_delimiter ? params.original_names_key : null)
    def attach_args = attach_on ? "--on '${attach_on}'" : ''
    def concat_args = "--join ${params.concat_join}"
    def inspect_args = "--batch-key '${params.batch_key}' --label-key '${params.label_key}' " +
        "--spatial-key '${params.spatial_key}'"
    def plot_args = "--dpi ${params.plot_dpi} --counts-key '${params.gex_counts_key}'"
    def spatial_args = "--spatial-key '${params.spatial_key}' --slice-key '${params.slice_key}'"
    def scib_args = "--batch-key '${params.batch_key}' --label-key '${params.label_key}' " +
        "--fraction ${params.scib_fraction} --seed ${params.seed}"
    // Engines of the kNN graph, UMAP, t-SNE and scib-metrics (a route step's engine is a run parameter, resolved in
    // runSpecs); with --engine auto (the default), all 'gpu'
    def neighbors_engine = resolveEngine('neighbors', params.neighbors_engine ?: params.engine)
    def umap_engine = resolveEngine('umap', params.umap_engine ?: params.engine)
    def tsne_engine = resolveEngine('tsne', params.tsne_engine ?: params.engine)
    def scib_engine = resolveEngine('scib', params.scib_engine ?: params.engine)
    // The low-dimensional visualisations to compute, in --lowdim's order: [umap, tsne]
    def lowdim = lowdimMethods(params.lowdim)
    // The parameters of the kNN graph, the UMAP and the t-SNE, the same for every run (routes.nf builds their
    // arguments, and the listings show them): [neighbors_engine: 'gpu', neighbors_n_neighbors: '15'],
    // [seed: '4', umap_engine: 'gpu', umap_min_dist: '0.5'] and [seed: '4', tsne_engine: 'gpu', tsne_perplexity: '30.0']
    def neighbors_params = [neighbors_engine: neighbors_engine, neighbors_n_neighbors: "${params.neighbors_n_neighbors}"]
    def umap_params = [seed: "${params.seed}", umap_engine: umap_engine, umap_min_dist: "${params.umap_min_dist}"]
    def tsne_params = [seed: "${params.seed}", tsne_engine: tsne_engine, tsne_perplexity: "${params.tsne_perplexity}"]

    // STEP 1: members
    // rows: List<Row>, once: the samplesheet's 7 rows, gathered in samplesheet order (toList: collect's Bag does not
    // keep the order, which a pooled dataset is concatenated in) and checked against each other and against the
    // runs. Every problem is reported, then the run stops. (The check is a map: an error raised in flatMap is
    // reported only as an UndeclaredThrowableException.) None from the embeddings sheet: toList gives an empty list,
    // which flatMap drops (it also makes the Value a channel again).
    rows = (params.input != null ? params.input : channel.empty())
        .toList()
        .flatMap { list -> params.input != null ? [list] : [] }
        .map { list ->
            def problems = checkRows(list, specs, params.multiome_mode)
            if (problems) {
                error(problems.join('\n'))
            }
            if (params.multiome_mode == 'all') {
                unpairedSamples(list).entrySet().each { e ->
                    def many = e.value.size() > 1
                    log.warn("Dataset ${e.key}: ${e.value.join(', ')} ${many ? 'have' : 'has'} only one modality, " +
                             "so the shared-cell runs leave ${many ? 'them' : 'it'} out; " +
                             "${many ? 'they stay' : 'it stays'} in the runs on each modality's own cells " +
                             "(${e.key}/gex, ${e.key}/atac)")
                }
            }
            list
        }
    // members: Member, 11, e.g. atlas.gex's S1.gex: one per row and modality it names, with the row's place in the
    // samplesheet and its dataset's folders (dir 'atlas/gex', shared 'atlas')
    members = rows.flatMap { rs -> membersOf(rs, params.multiome_mode) }

    // STEP 2: INGEST. assays: Assay, 6, e.g. S1.gex
    assays = INGEST(members, name_args, attach_args)

    // From the embeddings sheet instead (none from a samplesheet), its rows gathered and checked against each other
    // in the same way: sheet: List<EmbeddingInput>, once, e.g. the 4 rows of atlas.gex and pbmc.gex
    sheet = (params.embeddings != null ? params.embeddings : channel.empty())
        .toList()
        .flatMap { list -> params.embeddings != null ? [list] : [] }
        .map { list ->
            def problems = checkEmbeddingRows(list)
            if (problems) {
                error(problems.join('\n'))
            }
            list
        }
    // imported: Imported, one per row, e.g. atlas.gex.scvi
    imported = sheet.flatMap { list -> importedOf(list) }
    // given.datasets: Dataset, one per dataset of the sheet, e.g. atlas.gex; given.embeddings: Embedding, one per row,
    // e.g. atlas.gex.scvi
    given = FROM_EMBEDDINGS(imported, inspect_args)

    // STEP 3: DATASETS. built: Dataset, 9, e.g. atlas.gex, each on its own cells
    built = DATASETS(members, assays, params.batch_key, concat_args, inspect_args)
    // shared: Dataset, 6, e.g. atlas.shared.gex: the cells both modalities of S1, S2 and atlas share
    shared = SHARED(built.filter { d -> d.shared != null }, inspect_args)
    // datasets: Dataset, 15, e.g. atlas.gex and atlas.shared.gex: the datasets the runs are computed on, those on
    // their own cells that have a folder (dir), and the shared ones (from the embeddings sheet, given.datasets)
    datasets = built.filter { d -> d.dir != null }.mix(shared).mix(given.datasets)

    // STEP 4: runs
    // located: Dataset, 15, e.g. atlas.gex: the same datasets, each checked to have what a run that applies to it reads
    // besides its counts: the cells' coordinates (a spatial step: spatialSteps in workflows/routes.nf), and each gene's
    // spliced and unspliced counts (a splicing step: splicingSteps); one without them stops the run here, before any of
    // its runs starts. (A map: an error raised in flatMap is reported only as an UndeclaredThrowableException.)
    located = datasets.map { d ->
        def unit = d.unit == d.id ? [d.modality] : ['gex', 'atac', 'multiome']
        def own = d.unit != d.id && d.modality == 'gex' ? ['gex', 'multiome'] : [d.modality]
        def applying = unitSpecs(specs, baselines, unit, d.name, d.n_batches)
            .findAll { s -> s.modality in own }.toList()
        def spatial = applying.findAll { s -> s.steps.any { step -> step in spatialSteps() } }
            .collect { s -> s.run }.toList()
        if (spatial && d.n_spatial_dims < 2) {
            error("Dataset ${d.id} has no coordinates in obsm['${params.spatial_key}'], which ${readersOf(spatial)}: " +
                  "give their obsm key with --spatial_key, or leave the dataset out of those runs with their " +
                  '`datasets` patterns')
        }
        def splicing = applying.findAll { s -> s.steps.any { step -> step in splicingSteps() } }
            .collect { s -> s.run }.toList()
        def wanted = applying.findAll { s -> splicing.contains(s.run) }.collectMany { s ->
            ['spliced_key', 'unspliced_key'].collectMany { k -> s.params[k].tokenize(',').collect { e -> e.trim() } }
        }.toList()
        def missing = wanted.findAll { e -> !d.elements.contains(e) }.toUnique().toList()
        if (missing) {
            error("Dataset ${d.id} has no ${missing.join(', ')}, which ${readersOf(splicing)} as spliced or " +
                  "unspliced counts (it has ${d.elements.join(', ')}): give their elements with --spliced_key and " +
                  '--unspliced_key, or leave the dataset out of those runs with their `datasets` patterns')
        }
        d
    }
    // runs: Run, 59, e.g. atlas.gex.pca_grid-01. Each dataset gets every run of its modality whose `datasets`
    // patterns match its name (an empty list matches every name; a shared dataset's name is its dataset's, atlas),
    // with what later steps need from the dataset and its unit's run count: atlas.gex has 5 runs, pbmc.D1.gex 6
    // (pca_scaled's 'pbmc.*' matches it), atlas.atac 2, and the unit atlas.shared 7, the 5 of atlas.shared.gex and the
    // 2 of atlas.shared.atac. A dataset scib scores (two or more batches) also gets its modality's baseline, scib's
    // reference, which n_runs leaves out: atlas.gex's and atlas.shared.gex's pca_baseline, atlas.atac's and
    // atlas.shared.atac's lsi_baseline. A run that integrates batches (integrate: harmony) applies only to datasets
    // with two or more batches; the others leave it out, with a warning, and a dataset left with no run is not
    // published. A multiome run is a run of its shared folder's gex dataset, with modality multiome, and applies
    // where both its gex_run and its atac_run do.
    runs = located.flatMap { d ->
        def unit = d.unit == d.id ? [d.modality] : ['gex', 'atac', 'multiome']
        def matching = unitSpecs(specs, baselines, unit, d.name, 2)
        def applies = unitSpecs(specs, baselines, unit, d.name, d.n_batches)
        def applied = applies.collect { s -> s.run }.toList()
        def own = d.unit != d.id && d.modality == 'gex' ? ['gex', 'multiome'] : [d.modality]
        def unbatched = matching.findAll { s -> s.modality in own && !applied.contains(s.run) }
            .collect { s -> s.run }.toList()
        def mine = applies.findAll { s -> s.modality in own }.toList()
        if (unbatched) {
            log.warn("Dataset ${d.id} has one batch in ${params.batch_key}, so the runs that integrate batches leave " +
                     "it out: ${unbatched.join(', ')}" + (mine ? '' : '. It has no run left, so it is not published'))
        }
        def reference = specs.findAll { s -> s.run == baselines[d.modality] && d.n_batches > 1 }.toList()
        (mine + reference).collect { s ->
            record(id: "${d.id}.${s.run}", run: s.run, dataset: d.id, unit: d.unit, modality: s.modality, dir: d.dir,
                   route: s.route, steps: s.steps, tasks: s.tasks, params: s.params, adata: d.adata, nnz: d.nnz,
                   n_batches: d.n_batches, n_labels: d.n_labels, n_runs: applies.size())
        }.toList()
    }

    // STEP 5: the embeddings. single: Embedding, 59 (49 gex, 10 atac), e.g. atlas.gex.pca_grid-01. A baseline
    // shares its task with a run of the same parameters (atlas.gex's pca_baseline is pca's PCA), so it costs nothing
    // more then.
    gex = EMBED_GEX(runs.filter { r -> r.modality == 'gex' })
    atac = EMBED_ATAC(runs.filter { r -> r.modality == 'atac' })
    single = INTEGRATE(gex.embeddings.mix(atac.embeddings))
    // computed: Embedding, those and the multiome runs' (none on the running example), each from the embeddings of the
    // two runs it names in its shared folder, e.g. atlas.shared.gex.wnn from atlas.shared.gex.pca and
    // atlas.shared.atac.lsi
    multiome = EMBED_MULTIOME(runs.filter { r -> r.modality == 'multiome' }, single, neighbors_params)
    computed = single.mix(multiome.embeddings)
    // trained: Model, none on the running example, e.g. atlas.gex.scvi: the generative models, once per task that
    // trained one
    trained = gex.models.mix(atac.models).mix(multiome.models)
    // embeddings: Embedding, 55, e.g. atlas.gex.pca_grid-01: the runs, which every later step and output gets (from
    // the embeddings sheet, given.embeddings)
    embeddings = computed.filter { e -> e.run != baselines[e.modality] }.mix(given.embeddings)
    // references: Embedding, 4, e.g. atlas.gex.pca_baseline: the baselines, for EVALUATE only (none without --scib)
    references = computed.filter { e -> e.run == baselines[e.modality] }

    // STEP 6: the kNN graph of every embedding. graphs: Neighbors, 55, e.g. atlas.gex.pca_grid-01
    graphs = NEIGHBORS(embeddings, neighbors_params)

    // STEP 7: figures and scores, each turned on by its parameter (`filter { _g -> !lowdim.isEmpty() }` passes every
    // graph or none, so no task of that subworkflow starts with --lowdim none), and each folder's listings and slim
    // object of embeddings (a shared folder's objects of its two datasets instead), with a copy of the counts object of the
    // other folders with --assemble. Each gathers the runs of a unit: a dataset, or a shared folder's two.
    // vis.lowdims: Lowdim, 110, e.g. atlas.gex.pca_grid-01.tsne; vis.plots: Plots, 24, e.g. atlas.shared.tsne
    vis = VISUALISE(
        graphs.filter { _g -> !lowdim.isEmpty() }, lowdim, umap_params, tsne_params, params.plot_color_by,
        params.batch_key, params.label_key, plot_args, spatial_args
    )
    // ev.scores: Scores, 14, e.g. atlas.gex.pca_grid-01; ev.tables: ScoreTable, 3, e.g. atlas.shared
    ev = EVALUATE(embeddings.filter { _e -> params.scib }, references, scib_args, scib_engine,
                  graphs.filter { _g -> params.scib })
    // asm.master: Master, 12, e.g. atlas.gex (atlas.gex.embeddings.h5ad and its listings); asm.arrays: Arrays, 55,
    // e.g. atlas.gex.pca_grid-01 (its numpy and npz files); asm.assembled: Assembled, 9 with --assemble, else none,
    // e.g. atlas.gex (atlas.gex.assembled.h5ad); asm.shared: Assembled, 6, e.g. atlas.shared.gex
    // (atlas.shared.gex.h5ad); asm.processed: ProcessedRow, 24, e.g. atlas.gex.hvg-01 (the matrix pca-01 and pca-04
    // read); asm.processed_listings: ProcessedListing, 12, e.g. atlas.gex
    asm = ASSEMBLE(embeddings, graphs, vis.lowdims, lowdim, params.assemble)
    // with_arrays: Embedding with embedding_npy, connectivities_npz, distances_npz, umap_npy and tsne_npy, 55, e.g.
    // atlas.gex.pca_grid-01: each run with its numpy and npz files (asm.arrays, joined back by id)
    with_arrays = embeddings.join(asm.arrays, by: 'id')
    // run_rows: Map, 10, e.g. pca_grid-01, the rows of runs.csv: one per run name, with every resolved parameter
    // (runRows, below), the baselines left out; from the embeddings sheet, one per run name and parameters, e.g. scvi
    // (importedRunRows, below)
    run_rows = channel.fromList(runRows(specs.findAll { s -> !(s.run in baselines.values()) }.toList()))
        .mix(sheet.flatMap { list -> importedRunRows(importedOf(list)) })

    // STEP 8: REPORT_HTML, once, when every folder's figures and scores are in
    // report_items: record(unit, dir, kind, name, file), e.g. atlas.gex's comparison figure tsne/celltype.png: a line
    // per folder (kind unit, no file), its comparison figures on each method's coordinates (umap_figure, tsne_figure)
    // and figures on the cells' coordinates (plots/spatial/, spatial_figure), its scib table and figure and its kNN
    // agreement table and figure (with --lowdim and --scib)
    report_items = asm.master.map { m -> record(unit: m.id, dir: m.dir, kind: 'unit', name: m.id, file: null) }
        .mix(vis.plots.flatMap { p ->
            p.plots
                .findAll { f -> f.parent.parent.name == 'plots' && f.parent.name in [p.method, 'spatial'] }
                .collect { f ->
                    record(unit: p.dataset, dir: p.dir,
                           kind: f.parent.name == 'spatial' ? 'spatial_figure' : "${p.method}_figure",
                           name: f.baseName, file: f)
                }.toList()
        })
        .mix(ev.tables.flatMap { t ->
            [record(unit: t.id, dir: t.dir, kind: 'scib_table', name: 'scib', file: t.table),
             record(unit: t.id, dir: t.dir, kind: 'scib_figure', name: 'scib', file: t.figure)]
        })
        .mix(ev.agreements.flatMap { t ->
            [record(unit: t.id, dir: t.dir, kind: 'agreement_table', name: 'knn_agreement', file: t.table),
             record(unit: t.id, dir: t.dir, kind: 'agreement_figure', name: 'knn_agreement', file: t.figure)]
        })
    // report_inputs: record(id, files, manifest, runs), once: the items in a fixed order, the manifest saying what
    // each file is (its position in files), and runs.csv's text
    report_inputs = report_items.filter { _i -> params.report }
        .collect()
        .flatMap { items ->
            def sorted = items.toSorted { i -> "${i.unit}\t${i.kind}\t${i.name}" }
            def files = sorted.findAll { i -> i.file != null }.toList()
            def keys = files.collect { i -> "${i.unit}\t${i.kind}\t${i.name}" }.toList()
            def manifest = sorted.collect { i ->
                def position = i.file != null ? keys.indexOf("${i.unit}\t${i.kind}\t${i.name}") : -1
                "${i.unit}\t${i.dir}\t${i.kind}\t${i.name}\t${position}"
            }.join('\n')
            [record(id: 'report', files: files.collect { i -> i.file }.toList(), manifest: manifest)]
        }
        .join(run_rows.filter { _r -> params.report }.collect()
                  .flatMap { list -> [record(id: 'report', runs: csvText(list.toSorted { r -> r['run'] }.toList()))] },
              by: 'id')
    // report: record(id, report), once: report.html
    report = REPORT_HTML(
        report_inputs.map { r -> record(id: r.id, files: r.files, manifest: r.manifest, runs: r.runs,
                                        report_html_args: "--version '${workflow.manifest.version}'",
                                        output_prefix: 'report') }
    )

    publish:
    // datasets: DatasetRow, 15, e.g. atlas.gex (samples 'S1;S2;S3'), the rows of index/datasets.csv: each counts
    // object is copied into its folder, unless it comes from the embeddings sheet; a shared dataset's is its counts
    // with its runs' obsm entries (asm.shared, joined by id), e.g. atlas.shared.gex (samples 'S1;S2'). A dataset left
    // with no run (its only runs integrate batches, and it has one) is not published; a shared one then has no
    // assembled object, so the join leaves it out.
    datasets = datasets.filter { d -> d.unit == d.id }
        .filter { d ->
            params.embeddings != null || unitSpecs(specs, baselines, [d.modality], d.name, d.n_batches).size() > 0
        }
        .map { d ->
            record(id: d.id, name: d.name, modality: d.modality, samples: d.samples.join(';'), dir: d.dir,
                   n_obs: d.n_obs, n_batches: d.n_batches, n_labels: d.n_labels, adata: d.adata, summary: d.summary,
                   copy: params.embeddings != null ? null : d.adata)
        }
        .mix(
            datasets.filter { d -> d.unit != d.id }
                .join(asm.shared.map { a -> record(id: a.id, object: a.assembled) }, by: 'id')
                .map { d ->
                    record(id: d.id, name: d.name, modality: d.modality, samples: d.samples.join(';'), dir: d.dir,
                           n_obs: d.n_obs, n_batches: d.n_batches, n_labels: d.n_labels, adata: d.object,
                           summary: d.summary, copy: d.object)
                }
        )
    // embeddings: EmbeddingRow, 55, e.g. atlas.gex.pca_grid-01, the rows of index/embeddings.csv: the run's obsm keys
    // in its dataset's slim object (X_pca_grid-01, X_umap_pca_grid-01, X_tsne_pca_grid-01), where that object is
    // published
    // ('<outdir>/atlas/gex/atlas.gex.embeddings.h5ad'; in a shared folder, its dataset's object with counts,
    // '<outdir>/atlas/atlas.shared.gex.h5ad'), its numpy and npz files (published with this row, so the index names
    // their copies), where the counts object is ('.../atlas.gex.h5ad', or where the embeddings sheet points), and the
    // run's parameters ('gex_counts_key=X;hvg_flavor=seurat;...', as the embeddings sheet gave them). modality is the
    // dataset's: a multiome run's row is in its shared folder's gex dataset, and its route says it is multiome.
    embeddings = with_arrays.map { e ->
        def object = "${workflow.outputDir}/${e.dir}/${e.dataset}.h5ad"
        def own = e.unit == e.dataset
        record(id: e.id, run: e.run, dataset: e.dataset, modality: e.dataset.substring(e.dataset.lastIndexOf('.') + 1),
               route: e.route, dir: e.dir, key: "X_${e.run}", umap_key: 'umap' in lowdim ? "X_umap_${e.run}" : null,
               tsne_key: 'tsne' in lowdim ? "X_tsne_${e.run}" : null,
               embeddings: own ? "${workflow.outputDir}/${e.dir}/${e.dataset}.embeddings.h5ad" : object,
               embedding_npy: e.embedding_npy, connectivities_npz: e.connectivities_npz,
               distances_npz: e.distances_npz, umap_npy: e.umap_npy, tsne_npy: e.tsne_npy,
               adata: !own
                   ? object
                   : (params.embeddings != null
                       ? "${e.adata}"
                       : "${workflow.outputDir}/${e.dir}/${e.dataset}.${e.adata.extension}"),
               params: paramsText(e.params))
    }
    // runs: Map, 10, e.g. pca_grid-01, the rows of runs.csv (run_rows)
    runs = run_rows
    // The subworkflows' channels as they are: plots (24), scores (14), scib (the score tables, 3), master (12) and
    // assembled (9 with --assemble)
    plots = vis.plots
    scores = ev.scores
    scib = ev.tables
    agreement = ev.agreements
    report = report.map { r -> r.report }
    master = asm.master
    assembled = asm.assembled
    // processed: ProcessedRow, 24, e.g. atlas.gex.hvg-01, the rows of index/processed.csv: each matrix an embedding
    // read, once per task that wrote it (none for a run that reads the counts object, or from the embeddings sheet);
    // processed_listings: ProcessedListing, 12, e.g. atlas.gex, each folder's listing of them
    processed = asm.processed
    processed_listings = asm.processed_listings
    // models: Model, none on the running example, e.g. atlas.gex.scvi, the rows of index/models.csv: each trained
    // model, once per task (trained)
    models = trained
    // versions: software_versions.yml, nf-core's collated versions file: every module sends record(process, tool,
    // version) to the 'versions' topic once per task, e.g. record(process: 'EMBED_GEX:SCANPY_PCA', tool: 'scanpy',
    // version: '1.12.6'); they are gathered once the run ends and written by process (versionsYaml, below)
    versions = channel.topic('versions')
        .map { v -> "${v.process}\t${v.tool}\t${v.version}" }
        .unique()
        .collect()
        .flatMap { lines ->
            [versionsYaml(lines.toList(), "${workflow.manifest.name}", "${workflow.manifest.version}",
                          "${nextflow.version}")]
        }
        .collectFile(name: 'software_versions.yml')
}

// OUTPUTS: where each publish channel's files land under --outdir, and its index file in index/ (docs/reference/outputs.md).
// The outputs of a step that is off (--lowdim none, --scib, --assemble) are off too, so no empty index file is written.
// A dataset's files go in its folder (`dir`), e.g. atlas/gex for atlas.gex, samples/S1/gex for S1.gex, samples/S3 for
// S3.gex (S3 has no ATAC), pbmc/D1 for the split part pbmc.D1.gex, and atlas for the shared datasets atlas.shared.gex
// and atlas.shared.atac, whose runs share the folder's files (listings, figures, scores). Example paths are for
// atlas.gex and its run pca_grid-01.
output {
    // index/datasets.csv, and each dataset's counts object and summary in its folder: atlas/gex/atlas.gex.h5ad,
    // atlas/gex/atlas.gex.inspect.json (an input used as it is keeps its extension: .h5ad or .zarr); a shared
    // dataset's object holds its runs' obsm entries too, atlas/atlas.shared.gex.h5ad. From the embeddings sheet, the
    // counts objects are not copied (copy is null: a null path is not published).
    datasets: Channel<DatasetRow> {
        path { d ->
            d.copy >> "${d.dir}/${d.id}.${d.adata.extension}"
            d.summary >> "${d.dir}/${d.id}.inspect.json"
        }
        index {
            path 'index/datasets.csv'
            header(['id', 'name', 'modality', 'samples', 'dir', 'n_obs', 'n_batches', 'n_labels', 'adata', 'summary'])
        }
    }
    // index/embeddings.csv, and each run's embedding, kNN graph, UMAP and t-SNE as numpy and npz files, in subfolders
    // of what they hold (only the listings are at the top of embeddings/, neighbors/ and lowdim/):
    // atlas/gex/embeddings/runs/pca_grid-01.npy, atlas/gex/neighbors/connectivities/pca_grid-01.npz and
    // neighbors/distances/pca_grid-01.npz, atlas/gex/lowdim/umap/pca_grid-01.npy and lowdim/tsne/pca_grid-01.npy (none
    // when --lowdim leaves the method out: a null path is not published)
    embeddings: Channel<EmbeddingRow> {
        path { e ->
            e.embedding_npy >> "${e.dir}/embeddings/runs/${e.run}.npy"
            e.connectivities_npz >> "${e.dir}/neighbors/connectivities/${e.run}.npz"
            e.distances_npz >> "${e.dir}/neighbors/distances/${e.run}.npz"
            e.umap_npy >> "${e.dir}/lowdim/umap/${e.run}.npy"
            e.tsne_npy >> "${e.dir}/lowdim/tsne/${e.run}.npy"
        }
        index {
            path 'index/embeddings.csv'
            header true
        }
    }
    // runs.csv, at the top: what each run name stands for, shared by every dataset and sample
    runs: Channel<Map<String, String>> {
        index {
            path 'runs.csv'
            header true
        }
    }
    // every figure of a dataset, in its folder's plots/, a folder per method: a comparison per colour,
    // atlas/gex/plots/tsne/celltype.png, and a folder per colour with a figure per run,
    // atlas/gex/plots/tsne/celltype/pca_grid-01.png, ...; and the cells at their coordinates, plots/spatial/
    plots: Channel<Plots> {
        enabled params.lowdim != 'none'
        path { p -> "${p.dir}/" }
    }
    // atlas/gex/scib/runs/pca_grid-01.csv: the scores of the run's embedding task, whose id is in the run column
    scores: Channel<Scores> {
        enabled params.scib
        path { s -> s.scores >> "${s.dir}/scib/runs/${s.run}.csv" }
    }
    // index/scib.csv, and each table and figure in its folder's scib/: atlas/gex/scib/atlas.gex.scib.csv and .svg
    scib: Channel<ScoreTable> {
        enabled params.scib
        path { t -> "${t.dir}/scib/" }
        index {
            path 'index/scib.csv'
            header true
        }
    }
    // each folder's slim object, atlas/gex/atlas.gex.embeddings.h5ad (none in a shared folder, whose two objects hold
    // the obsm entries: a null path is not published); the listings of its embeddings, kNN graphs, UMAPs and t-SNEs,
    // atlas/gex/embeddings/embeddings.csv and .json, atlas/gex/neighbors/neighbors.csv and .json,
    // atlas/gex/lowdim/umap.csv and .json and atlas/gex/lowdim/tsne.csv and .json (each none when --lowdim leaves its
    // method out); and its cells in order (the rows of every numpy and npz file), atlas/gex/obs_names.txt
    master: Channel<Master> {
        path { m ->
            m.embeddings >> "${m.dir}/${m.dataset}.embeddings.h5ad"
            m.table >> "${m.dir}/embeddings/embeddings.csv"
            m.listing >> "${m.dir}/embeddings/embeddings.json"
            m.neighbors_table >> "${m.dir}/neighbors/neighbors.csv"
            m.neighbors_listing >> "${m.dir}/neighbors/neighbors.json"
            m.umap_table >> "${m.dir}/lowdim/umap.csv"
            m.umap_listing >> "${m.dir}/lowdim/umap.json"
            m.tsne_table >> "${m.dir}/lowdim/tsne.csv"
            m.tsne_listing >> "${m.dir}/lowdim/tsne.json"
            m.obs_names >> "${m.dir}/obs_names.txt"
        }
    }
    // index/knn_agreement.csv, and each folder's kNN agreement table and heatmap in its scib/:
    // atlas/gex/scib/atlas.gex.knn_agreement.csv and .svg (folders with two or more runs)
    agreement: Channel<ScoreTable> {
        enabled params.scib
        path { t -> "${t.dir}/scib/" }
        index {
            path 'index/knn_agreement.csv'
            header true
        }
    }
    // report.html, at the top
    report: Channel<Path> {
        enabled params.report
        path '.'
    }
    // with --assemble: index/assembled.csv, and atlas/gex/atlas.gex.assembled.h5ad
    assembled: Channel<Assembled> {
        enabled params.assemble
        path { a -> a.assembled >> "${a.dir}/${a.dataset}.assembled.h5ad" }
        index {
            path 'index/assembled.csv'
            header true
        }
    }
    // index/processed.csv, and each matrix an embedding read in its folder's processed/tasks/, named after the task
    // that wrote it: atlas/gex/processed/tasks/hvg-01.h5ad
    processed: Channel<ProcessedRow> {
        path { p -> p.h5ad >> "${p.dir}/processed/tasks/${p.task}.h5ad" }
        index {
            path 'index/processed.csv'
            header true
        }
    }
    // each dataset's listing of its processed matrices: atlas/gex/processed/processed.csv
    processed_listings: Channel<ProcessedListing> {
        path { l -> l.table >> "${l.dir}/processed/processed.csv" }
    }
    // index/models.csv, and each trained model in its folder's models/tasks/, named after the task that trained it:
    // atlas/gex/models/tasks/scvi/ (model.pt and history.csv)
    models: Channel<Model> {
        path { m -> m.model >> "${m.dir}/models/tasks/${m.task}" }
        index {
            path 'index/models.csv'
            header true
        }
    }
    // software_versions.yml, at the top
    versions: Channel<Path> {
        path '.'
    }
}

// SAMPLESHEET

// The members of the samplesheet's rows: one per row and modality it names, in the dataset <name>.<modality>, where
// the name is the row's dataset, or its id when it has none. `position` is the row's place in the samplesheet. The
// dataset's folder under --outdir needs every row to know: its name, under samples/ for the rows without a dataset
// when other rows name one. A dataset with one modality runs on its own cells there (`dir`). One with both has its
// shared-cell runs there (`shared`, sharedNames) and its own-cell runs in <folder>/<modality> (`dir`, unless
// --multiome_mode is shared: then it runs only on the shared cells, and dir is null). (The rows come as a list: a row
// read from a samplesheet without some columns is not a complete Row, so it cannot be passed as one.)
//
//   [..., Row(id: 'S1', dataset: 'atlas', gex: gex.h5ad, atac: atac.h5ad, ...), ...], 'all'     the 4th row
//     -> [..., Member(dataset: 'atlas.gex', name: 'atlas', assay: 'S1.gex', sample: 'S1', modality: 'gex',
//                     source: gex.h5ad, position: 3, dir: 'atlas/gex', shared: 'atlas', ...),
//              Member(dataset: 'atlas.atac', ..., assay: 'S1.atac', modality: 'atac', source: atac.h5ad,
//                     dir: 'atlas/atac', shared: 'atlas', ...), ...]
//   the same, 'shared'            -> dir null, shared 'atlas'   (with a samplesheet that pairs every sample of atlas)
//   the same, 'independent'       -> dir 'atlas/gex', shared null
//   the 3rd row, Row(id: 'S3', dataset: null, gex: ..., atac: null)  -> Member(dataset: 'S3.gex', ...,
//                                                                        dir: 'samples/S3', shared: null)
//   a samplesheet of gex rows without datasets                      -> Member(dataset: 'S1.gex', ..., dir: 'S1')
def membersOf(rows: List<Row>, mode: String) -> List<Member> {
    def named = rows.any { r -> r.dataset }
    def shared = sharedNames(rows, mode)
    return (0..<rows.size()).collectMany { i ->
        def row = rows[i]
        def name = row.dataset ?: row.id
        def mine = rows.findAll { r -> (r.dataset ?: r.id) == name }.toList()
        def both = mine.any { r -> r.gex } && mine.any { r -> r.atac }
        def folder = row.dataset ?: (named ? "samples/${row.id}" : row.id)
        [gex: row.gex, atac: row.atac].entrySet().findAll { e -> e.value }.collect { e ->
            def dir = !both ? "${folder}" : (mode != 'shared' ? "${folder}/${e.key}" : null)
            record(dataset: "${name}.${e.key}", name: name, assay: "${row.id}.${e.key}", sample: row.id,
                   modality: e.key, source: e.value, metadata: row.metadata, split_by: row.split_by, position: i,
                   dir: dir, shared: name in shared ? "${folder}" : null)
        }.toList()
    }.toList()
}

// The samples of each dataset with both modalities that do not give both in it, by dataset name. A sample is paired
// in a dataset when the dataset's rows give its gex and its atac.
//
//   rows of mixed: S1 (gex, atac), S3 (gex); rows of both: S1, S2 (gex, atac)   -> [mixed: ['S3']]
//   rows of sko: four samples with gex, sko4 with atac                         -> [sko: [<the four>, 'sko4']]
//   rows of one modality, or that pair every sample                            -> [:]
def unpairedSamples(rows: List<Row>) -> Map<String, List<String>> {
    def names = rows.collect { r -> r.dataset ?: r.id }.toUnique().toList()
    def empty: Map<String, List<String>> = [:]
    return names.inject(empty) { acc, name ->
        def mine = rows.findAll { r -> (r.dataset ?: r.id) == name }.toList()
        def both = mine.any { r -> r.gex } && mine.any { r -> r.atac }
        def unpaired = !both ? [] : mine.collect { r -> r.id }.toUnique().findAll { id ->
            def own = mine.findAll { r -> r.id == id }.toList()
            !(own.any { r -> r.gex } && own.any { r -> r.atac })
        }.toList()
        unpaired ? acc + [(name): unpaired] : acc
    }
}

// The datasets, by name, that get a shared folder: those whose rows give both modalities and pair at least one
// sample, unless --multiome_mode is independent
//
//   rows of atlas: S1, S2 (gex, atac), S3 (gex); rows of pbmc (gex); 'all'   -> ['atlas']
//   rows of sko, which pair no sample; 'all'                                -> []
//   any rows, 'independent'                                                 -> []
def sharedNames(rows: List<Row>, mode: String) -> List<String> {
    if (mode == 'independent') {
        return []
    }
    def unpaired = unpairedSamples(rows)
    return rows.collect { r -> r.dataset ?: r.id }.toUnique().findAll { name ->
        def mine = rows.findAll { r -> (r.dataset ?: r.id) == name }.toList()
        def missing = unpaired[name] ?: []
        def samples = mine.collect { r -> r.id }.toUnique()
        mine.any { r -> r.gex } && mine.any { r -> r.atac } && samples.size() > missing.size()
    }.toList()
}

// The problems that need every row, and the runs, to see (R18: no silent mismatch between the samplesheet and the
// runs sheet), as messages
//   - a sample listed in several datasets is ingested once, so the files its rows name must agree (a row may leave a
//     modality out, which keeps that modality of the sample out of the row's dataset)
//   - split_by applies to a dataset of one row
//   - the runs sheet and the samplesheet name the same modalities, and multiome routes have a shared folder to run in
//   - each `datasets:` pattern of the runs sheet matches a dataset of its run's modality (a multiome run's, a
//     dataset with a shared folder), and a multiome run's gex_run and atac_run apply wherever it does
//   - no dataset or sample is called samples, index or shared, the names of output folders and of shared units
//   - --multiome_mode shared: every sample of a dataset with both modalities gives both in it (unpairedSamples; all
//     leaves such samples out of the shared cells, with a warning in main.nf)
//   - a dataset with a shared folder (sharedNames) has runs of both modalities
//
//   rows S1 (gex a.h5ad), S1 (gex b.h5ad)           -> ['Sample S1 is listed with different gex files: a.h5ad, b.h5ad']
//   runs of gex:pca and atac:lsi, rows of gex only   -> ['The runs sheet has atac routes, but no samplesheet row has an
//                                                        atac input']
//   spectral's datasets: [atlsa]                     -> ["Run spectral: no atac dataset matches 'atlsa' in its
//                                                        datasets"]
//   datasets: [pbmc], pbmc split by donor            -> ["Run pca: ... matches 'pbmc' in its datasets (pbmc is split by
//                                                        donor: its datasets are pbmc.<value>, e.g. 'pbmc.*')"]
//   a row with dataset 'index'                       -> ['Dataset index: samples, index and shared are reserved
//                                                        names ...']
//   mixed: S1 (gex, atac), S3 (gex), 'shared'        -> ['Dataset mixed: --multiome_mode shared embeds its gex and atac
//                                                        on the cells they share, but S3 has only one modality ...']
//   spectral's datasets: [atlas] the only atac run,
//     a multiome sample S1, 'all'                    -> ['Dataset S1: its shared-cell runs need runs of both
//                                                        modalities, but no atac run applies to it ...']
//   wnn (gex_run pca, atac_run lsi), lsi's datasets
//     [atlas], a multiome sample S1, 'all'           -> ['Run wnn: its atac_run lsi does not apply to dataset S1 ...']
//   rows and runs that agree                         -> []
// The run specs that apply to a dataset's unit (both modalities' and the multiome runs for a shared dataset): those of
// its modalities whose `datasets` patterns match its name, without scib's baselines, and without the runs that
// integrate batches when it has one batch (n_batches 2 or more keeps them, which gives the runs that match); a
// multiome run applies where its patterns match and both its gex_run and its atac_run apply
//   unitSpecs(specs, baselines, ['gex'], 'S1', 1)                       ->  [pca, pca_regress]  (pca_harmony left out)
//   unitSpecs(specs, baselines, ['gex', 'atac', 'multiome'], 'S1', 1)   ->  [pca, ..., lsi, wnn]
//     (wnn: gex_run pca, atac_run lsi; a wnn on pca_harmony would be left out with it)
def unitSpecs(specs: List<RunSpec>, baselines: Map<String, String>, modalities: List<String>, name: String,
              nBatches: Integer) -> List<RunSpec> {
    def plain = specs.findAll { s ->
        s.modality in modalities && s.modality != 'multiome' && s.run != baselines[s.modality]
            && matchesAny(name, s.datasets) && (nBatches > 1 || !('harmony' in s.steps))
    }.toList()
    def names = plain.collect { s -> s.run }.toList()
    def joint = specs.findAll { s ->
        s.modality == 'multiome' && 'multiome' in modalities && matchesAny(name, s.datasets)
            && names.contains(s.params['gex_run']) && names.contains(s.params['atac_run'])
    }.toList()
    return plain + joint
}

// The runs that read something, for an error message
//   ['bivi']                  ->  'run bivi reads'
//   ['bivi', 'modes-01', 'modes-02']  ->  'runs bivi, modes-01 and modes-02 read'
def readersOf(runs: List<String>) -> String {
    return runs.size() == 1 ? "run ${runs[0]} reads" :
        "runs ${runs.subList(0, runs.size() - 1).join(', ')} and ${runs[-1]} read"
}

def checkRows(rows: List<Row>, specs: List<RunSpec>, mode: String) -> List<String> {
    def files = rows.groupBy { r -> r.id }.entrySet().collectMany { e ->
        def given = [
            gex: e.value.collect { r -> r.gex }.findAll { f -> f }.collect { f -> "${f}" }.toUnique().toList(),
            atac: e.value.collect { r -> r.atac }.findAll { f -> f }.collect { f -> "${f}" }.toUnique().toList(),
            metadata: e.value.collect { r -> r.metadata }.findAll { f -> f }.collect { f -> "${f}" }.toUnique().toList()
        ]
        given.entrySet().findAll { g -> g.value.size() > 1 }
            .collect { g -> "Sample ${e.key} is listed with different ${g.key} files: ${g.value.join(', ')}" }.toList()
    }.toList()
    def splits = rows.groupBy { r -> r.dataset ?: r.id }.entrySet()
        .findAll { e -> e.value.size() > 1 && e.value.any { r -> r.split_by } }
        .collect { e -> "Dataset ${e.key}: split_by applies to a dataset of one row, but it has ${e.value.size()}" }
        .toList()
    def given = ['gex', 'atac'].findAll { m -> rows.any { r -> m == 'gex' ? r.gex : r.atac } }.toList()
    def routed = specs.collect { s -> s.modality }.findAll { m -> m != 'multiome' }.toUnique().toList()
    def shared = sharedNames(rows, mode)
    def unrouted = routed.findAll { m -> !(m in given) }
        .collect { m -> "The runs sheet has ${m} routes, but no samplesheet row has an ${m} input" }.toList()
    def unused = given.findAll { m -> !(m in routed) }
        .collect { m -> "The samplesheet has ${m} inputs, but the runs sheet has no ${m} route" }.toList()
    def homeless = specs.any { s -> s.modality == 'multiome' } && !shared
        ? ['The runs sheet has multiome routes, but no dataset has a shared-cell folder (a dataset whose samples give ' +
           'both modalities, with --multiome_mode shared or all)']
        : []
    def unmatched = specs.collectMany { s ->
        def named = rows.findAll { r ->
            s.modality == 'multiome' ? (r.dataset ?: r.id) in shared : (s.modality == 'gex' ? r.gex != null : r.atac != null)
        }.toList()
        s.datasets.findAll { p -> !named.any { r -> couldMatch("${p}", r.dataset ?: r.id, r.split_by != null) } }
            .collect { p ->
                def split = named.find { r -> r.split_by && matchesAny(r.dataset ?: r.id, ["${p}"]) }
                def hint = split
                    ? " (${p} is split by ${split.split_by}: its datasets are ${p}.<value>, e.g. '${p}.*')"
                    : ''
                "Run ${s.run}: no ${s.modality} dataset matches '${p}' in its datasets${hint}"
            }.toList()
    }.toList()
    def reserved = rows.collect { r -> r.dataset ?: r.id }.findAll { n -> n in ['samples', 'index', 'shared'] }
        .toUnique()
        .collect { n -> "Dataset ${n}: samples, index and shared are reserved names (of output folders and shared " +
            'units), so no dataset or sample can have them' }.toList()
    def unpaired = mode != 'shared' ? [] : unpairedSamples(rows).entrySet().collect { e ->
        def many = e.value.size() > 1
        "Dataset ${e.key}: --multiome_mode shared embeds its gex and atac on the cells they share, but " +
            "${e.value.join(', ')} ${many ? 'have' : 'has'} only one modality in it. " +
            "Give ${many ? 'them' : 'it'} both, or use --multiome_mode all (the shared-cell runs leave " +
            "${many ? 'them' : 'it'} out, and each modality also runs on its own cells) or independent"
    }.toList()
    def inputs = specs.findAll { s -> s.modality == 'multiome' }.collectMany { s ->
        shared.findAll { name -> !s.datasets || s.datasets.any { p -> matchesAny(name, ["${p}"]) } }.collectMany { name ->
            ['gex_run', 'atac_run'].findAll { k ->
                def input = specs.find { o -> o.run == s.params[k] }
                input != null && input.datasets && !input.datasets.any { p -> matchesAny(name, ["${p}"]) }
            }.collect { k ->
                "Run ${s.run}: its ${k} ${s.params[k]} does not apply to dataset ${name} (${s.params[k]}'s datasets), " +
                    'so it has nothing to embed there: give the two the same datasets'
            }.toList()
        }.toList()
    }.toList()
    def lacking = shared.collectMany { name ->
        def split = rows.any { r -> (r.dataset ?: r.id) == name && r.split_by }
        ['gex', 'atac'].findAll { m ->
            !specs.any { s ->
                s.modality == m && !(s.run in baselineRuns().values()) &&
                    (!s.datasets || s.datasets.any { p -> couldMatch("${p}", name, split) })
            }
        }.collect { m ->
            "Dataset ${name}: its shared-cell runs need runs of both modalities, but no ${m} run applies to it (the " +
                "runs sheet's datasets): use --multiome_mode independent to run its other modality alone"
        }.toList()
    }.toList()
    return files + splits + unrouted + unused + homeless + unmatched + inputs + reserved + unpaired + lacking
}

// Whether a `datasets:` pattern can match a dataset of this name. A split dataset's parts are named <name>.<value>,
// and the values are only known once the object is read, so a pattern with a '.' is checked on its part before the
// first '.', and one without is checked on the name when it ends with '*' (which spans the '.<value>').
//
//   couldMatch('atlas', 'atlas', false)    -> true
//   couldMatch('pbmc.*', 'pbmc', true)     -> true     matches pbmc.D1, pbmc.D2, ...
//   couldMatch('pb*', 'pbmc', true)        -> true
//   couldMatch('pbmc', 'pbmc', true)       -> false    the parts are pbmc.<value>, never pbmc
def couldMatch(pattern: String, name: String, split: Boolean) -> Boolean {
    if (!split) {
        return matchesAny(name, [pattern])
    }
    if (pattern.contains('.')) {
        return matchesAny(name, [pattern.substring(0, pattern.indexOf('.'))])
    }
    return pattern.endsWith('*') && matchesAny(name, [pattern])
}

// EMBEDDINGS SHEET

// The embeddings of the embeddings sheet's rows (--embeddings), resolved: each with its id <dataset>.<run>, its
// dataset's name (the dataset less its .<modality>, and less .shared for a dataset of shared cells), its unit
// (<name>.shared for those, else the dataset), its route (external when the row gives none), its dataset's folder,
// its parameters (paramsOf), the number of rows of its dataset and of its unit, and absolute paths (a sheet's relative
// paths are relative to the launch folder, and the index files name the counts objects). The folder is the row's dir,
// or else the dataset's name with each '.' a level (a split part's sko_split.D1 goes to sko_split/D1), then, for a
// dataset of its own cells, /gex or /atac when the sheet has both modalities for that name. (The rows come as a list: a
// row read from a sheet without the optional columns is not a complete EmbeddingInput, so it cannot be passed as one.)
//
//   [EmbeddingInput(dataset: 'atlas.gex', modality: 'gex', run: 'scvi', key: 'X_scvi', embeddings: scvi.h5ad,
//                   adata: atlas.h5ad, route: null, dir: null, params: null), ...]   two rows of atlas.gex, gex only
//     -> [Imported(id: 'atlas.gex.scvi', dataset: 'atlas.gex', name: 'atlas', unit: 'atlas.gex', modality: 'gex',
//                  run: 'scvi', route: 'external', dir: 'atlas', key: 'X_scvi', embeddings: scvi.h5ad,
//                  adata: atlas.h5ad, params: [:], n_rows: 2, n_runs: 2), ...]
//   rows of atlas.gex and atlas.atac, without dirs                         -> dirs 'atlas/gex' and 'atlas/atac'
//   2 rows of atlas.shared.gex, 1 of atlas.shared.atac, without dirs       -> name 'atlas', unit 'atlas.shared', dir
//                                                                             'atlas', n_rows 2 or 1, n_runs 3
//   a row of index/embeddings.csv (route 'gex:pca', dir 'samples/S1/gex')  -> route 'gex:pca', dir 'samples/S1/gex'
def importedOf(rows: List<EmbeddingInput>) -> List<Imported> {
    def bases = rows.collect { r -> r.dataset.substring(0, r.dataset.length() - r.modality.length() - 1) }.toList()
    def units = (0..<rows.size()).collect { i -> bases[i].endsWith('.shared') ? bases[i] : rows[i].dataset }.toList()
    def names = bases.collect { b -> b.endsWith('.shared') ? b.substring(0, b.length() - '.shared'.length()) : b }
        .toList()
    return (0..<rows.size()).collect { i ->
        def r = rows[i]
        def name = names[i]
        def both = (0..<rows.size()).findAll { j -> names[j] == name }.collect { j -> rows[j].modality }
            .toUnique().size() > 1
        def folder = name.replace('.', '/')
        def own = units[i] == r.dataset
        record(id: "${r.dataset}.${r.run}", dataset: r.dataset, name: name, unit: units[i], modality: r.modality,
               run: r.run, route: r.route ?: 'external',
               dir: r.dir ?: (own && both ? "${folder}/${r.modality}" : folder), key: r.key,
               embeddings: file(r.embeddings.toUriString()), adata: file(r.adata.toUriString()),
               params: paramsOf(r.params), n_rows: rows.findAll { o -> o.dataset == r.dataset }.size(),
               n_runs: units.findAll { u -> u == units[i] }.size())
    }.toList()
}

// A run's parameters as index/embeddings.csv's params column writes them, and the embeddings sheet's column as a map:
// key=value pairs joined by ';', sorted by key (the schema checks the form; an empty value stays empty)
//
//   [pca_n_comps: '50', hvg_flavor: 'seurat', hvg_batch_key: '']  ->  'hvg_batch_key=;hvg_flavor=seurat;pca_n_comps=50'
//   'hvg_flavor=seurat;pca_n_comps=50'  ->  [hvg_flavor: 'seurat', pca_n_comps: '50'];   null or ''  ->  [:]
def paramsText(params: Map<String, String>) -> String {
    return params.keySet().toList().toSorted().collect { k -> "${k}=${params[k]}" }.join(';')
}

def paramsOf(text: String?) -> Map<String, String> {
    if (!text) {
        return [:]
    }
    def empty: Map<String, String> = [:]
    return text.tokenize(';').inject(empty) { acc, pair ->
        def at = pair.indexOf('=')
        acc + [(pair.substring(0, at)): pair.substring(at + 1)]
    }
}

// The problems of the embeddings sheet that need several rows to see, as messages (the schema checks each value)
//   - a dataset is <name>.<modality>, with its rows' modality
//   - each dataset has one counts object and one folder, and no other dataset has that folder, but for the other
//     modality of its shared unit (<name>.shared.gex and <name>.shared.atac)
//   - a dataset's embeddings have different run names, none of them scib's baselines
//   - no dataset's folder is index, where the index files go
//
//   dataset 'atlas.atac' on a gex row         -> ['Dataset atlas.atac: its name must end with .gex, its rows' modality']
//   atlas.gex's rows name a.h5ad and b.h5ad   -> ['Dataset atlas.gex has several counts objects (adata): a.h5ad, b.h5ad']
//   rows of a.gex and b.gex with dir 'x'      -> ['Datasets a.gex, b.gex have the same folder (dir): x']
//   two rows of atlas.gex named scvi          -> ['Dataset atlas.gex has several embeddings named scvi: give each its own
//                                                 run name']
//   a row of atlas.gex named pca_baseline     -> ["Dataset atlas.gex: run name pca_baseline is reserved for scib's
//                                                 baseline"]
//   rows that agree                           -> []
def checkEmbeddingRows(rows: List<EmbeddingInput>) -> List<String> {
    def modalities = rows.findAll { r -> !r.dataset.endsWith(".${r.modality}") }
        .collect { r -> "Dataset ${r.dataset}: its name must end with .${r.modality}, its rows' modality" }
        .toUnique().toList()
    def groups = rows.groupBy { r -> r.dataset }.entrySet()
    def adatas = groups.findAll { e -> e.value.collect { r -> "${r.adata}" }.toUnique().size() > 1 }
        .collect { e ->
            "Dataset ${e.key} has several counts objects (adata): " +
                e.value.collect { r -> "${r.adata}" }.toUnique().join(', ')
        }.toList()
    def dirs = groups.findAll { e -> e.value.collect { r -> r.dir ?: '' }.toUnique().size() > 1 }
        .collect { e ->
            "Dataset ${e.key} has several folders (dir): " +
                e.value.collect { r -> r.dir ? "'${r.dir}'" : '(none)' }.toUnique().join(', ')
        }.toList()
    // the folders, of the rows whose dataset is <name>.<modality>, as importedOf needs
    def valid = importedOf(rows.findAll { r -> r.dataset.endsWith(".${r.modality}") }.toList())
    def shared = valid.groupBy { i -> i.dir }.entrySet()
        .findAll { e ->
            e.value.collect { i -> i.dataset }.toUnique().size() > 1 &&
                (e.value.collect { i -> i.unit }.toUnique().size() > 1 || e.value.any { i -> i.unit == i.dataset })
        }
        .collect { e -> "Datasets ${e.value.collect { i -> i.dataset }.toUnique().join(', ')} have the same folder (dir): ${e.key}" }
        .toList()
    def index = valid.findAll { i -> i.dir == 'index' || i.dir.startsWith('index/') }
        .collect { i -> "Dataset ${i.dataset}: its folder ${i.dir} is where the index files go: give it another dir" }
        .toUnique().toList()
    def repeated = groups.collectMany { e ->
        def runs = e.value.collect { r -> r.run }.toList()
        runs.findAll { n -> runs.findAll { m -> m == n }.size() > 1 }.toUnique()
            .collect { n -> "Dataset ${e.key} has several embeddings named ${n}: give each its own run name" }.toList()
    }.toList()
    def reserved = rows.findAll { r -> r.run in baselineRuns().values() }
        .collect { r -> "Dataset ${r.dataset}: run name ${r.run} is reserved for scib's baseline" }.toUnique().toList()
    return modalities + adatas + dirs + shared + index + repeated + reserved
}

// RUNS

// The rows of runs.csv: one per run name, with its route, the datasets it is limited to and every parameter, each
// row with the same keys in the same order (the file's columns)
//
//   [RunSpec, ...] -> [[run:, route:, datasets:, steps:, <every parameter, in alphabetical order>], ...]
//
//   e.g. [run: pca-01, route: gex:pca, datasets: '', steps: 'log1pnorm>hvg>pca', ..., lsi_n_comps: '', ...,
//         pca_n_comps: '30', ...]                         a parameter the run does not read is empty
//        [run: lsi_wide, route: atac:lsi, datasets: 'atlas', steps: 'accessible>tfidf>lsi', ..., lsi_n_comps: '100',
//         ...]
def runRows(specs: List<RunSpec>) -> List<Map<String, String>> {
    def keys = specs.collectMany { s -> s.params.keySet() }.toUnique().toSorted().toList()
    return specs.collect { s ->
        def fixed = [run: s.run, route: s.route, datasets: s.datasets.join(';'), steps: s.steps.join('>')]
        fixed + keys.inject([:]) { acc, k -> acc + [(k): s.params[k] ?: ''] }
    }.toList()
}

// The rows of runs.csv from the embeddings sheet, with the same columns: one per run name, route and parameters (a
// name whose rows give different parameters has a row for each), with the datasets of those rows, no steps (the
// pipeline did not compute the embeddings) and every parameter of the sheet's params column
//
//   [Imported(dataset: 'atlas.gex', run: 'scvi', route: 'external', params: [n_latent: '10']),
//    Imported(dataset: 'pbmc.gex', run: 'scvi', ... the same), Imported(dataset: 'atlas.gex', run: 'pca', ...)]
//     -> [[run: 'scvi', route: 'external', datasets: 'atlas.gex;pbmc.gex', steps: '', n_latent: '10', ...], ...]
def importedRunRows(rows: List<Imported>) -> List<Map<String, String>> {
    def keys = rows.collectMany { r -> r.params.keySet() }.toUnique().toSorted().toList()
    def signatures = rows.collect { r -> "${r.run}\t${r.route}\t${paramsText(r.params)}" }.toList()
    return (0..<rows.size()).findAll { i -> signatures.indexOf(signatures[i]) == i }.collect { i ->
        def r = rows[i]
        def datasets = (0..<rows.size()).findAll { j -> signatures[j] == signatures[i] }
            .collect { j -> rows[j].dataset }.toList()
        def fixed = [run: r.run, route: r.route, datasets: datasets.join(';'), steps: '']
        fixed + keys.inject([:]) { acc, k -> acc + [(k): r.params[k] ?: ''] }
    }.toList()
}

// runs.csv's text, for the report: the columns of the first row, in its order, quoted where a value needs it
//   [[run: 'pca', route: 'gex:pca', regress: 'total_counts,n_genes_by_counts']]
//     -> 'run,route,regress\npca,gex:pca,"total_counts,n_genes_by_counts"\n'
def csvText(rows: List<Map<String, String>>) -> String {
    if (!rows) {
        return ''
    }
    def columns = rows[0].keySet().collect { k -> "${k}" }.toList()
    def lines = [columns.collect { c -> csvQuote(c) }.join(',')] +
        rows.collect { r -> columns.collect { c -> csvQuote("${r[c] ?: ''}") }.join(',') }.toList()
    return lines.join('\n') + '\n'
}

def csvQuote(value: String) -> String {
    return value.contains(',') || value.contains('"') || value.contains('\n')
        ? '"' + value.replace('"', '""') + '"'
        : value
}

// software_versions.yml, as nf-core pipelines write it: each process (the name after the last ':') with its tools'
// versions, then the pipeline's and Nextflow's under Workflow
//
//   ['EMBED_GEX:SCANPY_PCA\tscanpy\t1.12.6', 'INGEST:ADATA_ATTACHOBS\tduckdb\tv1.1.3',
//    'INGEST:ADATA_ATTACHOBS\tadata-cli\t0.18.1'], 'cellgeni/nf-sc-embedding', '0.5.0', '26.10.7'
//     -> ADATA_ATTACHOBS:
//          adata-cli: 0.18.1
//          duckdb: v1.1.3
//        SCANPY_PCA:
//          scanpy: 1.12.6
//        Workflow:
//          cellgeni/nf-sc-embedding: 0.5.0
//          Nextflow: 26.10.7
def versionsYaml(lines: List<String>, pipeline: String, version: String, nextflowVersion: String) -> String {
    def entries = lines.collect { line -> line.tokenize('\t') }.toList()
    def processes = entries.collect { e -> e[0].tokenize(':').last() }.toUnique().toSorted().toList()
    def blocks = processes.collect { p ->
        def tools = entries.findAll { e -> e[0].tokenize(':').last() == p }
            .collect { e -> "  ${e[1]}: ${e[2]}" }.toUnique().toSorted().toList()
        "${p}:\n" + tools.join('\n')
    }.toList()
    return (blocks + ["Workflow:\n  ${pipeline}: ${version}\n  Nextflow: ${nextflowVersion}"]).join('\n') + '\n'
}

// The runs as the log shows them at the start, the baselines (scib's references) last; from the embeddings sheet,
// there are no runs, only the baselines with --scib
//
//   [RunSpec, ...] -> log text, one line per run
//
//   e.g. 2 run(s):
//          pca: gex:pca = log1pnorm > hvg-01 > pca-01
//          lsi_wide: atac:lsi = accessible > tfidf > lsi (datasets atlas)
//        scib baseline(s), on the datasets scib scores:
//          pca_baseline: gex:pca = log1pnorm > hvg-01 > pca-01
def specsSummary(specs: List<RunSpec>, baselines: Map<String, String>) -> String {
    def runs = specs.findAll { s -> !(s.run in baselines.values()) }.toList()
    def refs = specs.findAll { s -> s.run in baselines.values() }.toList()
    def text = runs ? "\n${runs.size()} run(s):\n" + runs.collect { s -> specLine(s) }.join('\n') + '\n' : '\n'
    if (!refs) {
        return text
    }
    return text + "scib baseline(s), on the datasets scib scores:\n" + refs.collect { s -> specLine(s) }.join('\n') + '\n'
}

def specLine(s: RunSpec) -> String {
    def where = s.datasets ? " (datasets ${s.datasets.join(', ')})" : ''
    return "  ${s.run}: ${s.route} = ${s.tasks.values().join(' > ')}${where}"
}

// HELP MESSAGE: the parameter list itself is generated from nextflow_schema.json by nf-schema
def helpBefore() -> String {
    return '''
    ================
    nf-sc-embedding
    ================
    Cell embeddings of scRNA-seq, scATAC-seq and multiome AnnData, per sample or pooled, with UMAP and t-SNE figures
    and scib-metrics scores.

    == samplesheet (comma-separated) ==
    id,dataset,gex,atac,metadata,split_by
    S1,,/path/S1_gex.h5ad,/path/S1_atac.h5ad,,
    S2,,/path/S2/filtered_feature_bc_matrix.h5,,,
    S1,atlas,/path/S1_gex.h5ad,,,
    S2,atlas,/path/S2/filtered_feature_bc_matrix.h5,,,

    Rows with the same `dataset` are pooled into one dataset; without one, a sample is a dataset of its own. gex and
    atac take an .h5ad or .zarr store, a 10x .h5 file or a 10x mtx folder. split_by cuts a one-row dataset into one
    dataset per value of an obs column. A dataset given both gex and atac (S1 above) embeds them on the cells they
    share, side by side in its folder: --multiome_mode independent embeds each on its own cells instead, all does
    both.

    == runs sheet (YAML or JSON) ==
    - route: gex:pca
      pca_n_comps: [30, 50]
    - route: atac:lsi

    Each entry runs a route on every dataset of its modality; a list value is a grid axis.

    == or start from existing embeddings: --embeddings sheet.csv, without --input and --runs ==
    dataset,modality,run,key,embeddings,adata
    atlas.gex,gex,scvi,X_scvi,/path/atlas_scvi.h5ad,/path/atlas.h5ad

    Each row is obsm[key] of an .h5ad or .zarr, an embedding of the dataset <name>.<modality> whose counts object
    is adata. A previous run's index/embeddings.csv works as it is. UMAPs, t-SNEs, figures and scib scores follow as
    in a full run.

    Documentation: https://cellgeni.github.io/nf-sc-embedding/
    '''.stripIndent()
}
