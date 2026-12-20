nextflow.enable.types = true

include { SCANPY_HVG as SCANPY_HVG_BEFORE } from '../../../modules/cellgeni/scanpy/hvg'
include { SCANPY_LOG1PNORM } from '../../../modules/cellgeni/scanpy/log1pnorm'
include { SCANPY_PEARSONRESIDUALS } from '../../../modules/cellgeni/scanpy/pearsonresiduals'
include { SCANPY_PFLOG } from '../../../modules/cellgeni/scanpy/pflog'
include { SCANPY_HVG as SCANPY_HVG_AFTER } from '../../../modules/cellgeni/scanpy/hvg'
include { SCANPY_REGRESSOUT } from '../../../modules/cellgeni/scanpy/regressout'
include { RAPIDSSINGLECELL_REGRESSOUT } from '../../../modules/cellgeni/rapidssinglecell/regressout'
include { SCANPY_SCALE } from '../../../modules/cellgeni/scanpy/scale'
include { SCANPY_PCA } from '../../../modules/cellgeni/scanpy/pca'
include { RAPIDSSINGLECELL_PCA } from '../../../modules/cellgeni/rapidssinglecell/pca'
include { SCVITOOLS_SCVI } from '../../../modules/cellgeni/scvitools/scvi'
include { SCVITOOLS_SCANVI } from '../../../modules/cellgeni/scvitools/scanvi'
include { SCVITOOLS_RESOLVI } from '../../../modules/cellgeni/scvitools/resolvi'
include { SCVITOOLS_SCVIVA } from '../../../modules/cellgeni/scvitools/scviva'
include { PYBANKSY_BANKSY } from '../../../modules/cellgeni/pybanksy/banksy'
include { BIVI } from '../../../modules/cellgeni/bivi'
include { Run; Embedding; Model } from '../../../workflows/types'
include { banksyArgs; hvgArgs; log1pnormArgs; pcaArgs; regressArgs; resolviArgs; routeEmbedding; scanviArgs; scviArgs } from '../../../workflows/routes'
include { pearsonResidualsArgs; pflogArgs; scaleArgs; scvivaArgs; stepBefore } from '../../../workflows/routes'
include { biviArgs } from '../../../workflows/routes'

/*
 * EMBED_GEX: the gex routes, from runs to embeddings. A run's steps (workflows/routes.nf, runSteps) are
 *   gex:pca     [hvg on the counts] [normalisation] [hvg on the normalised values] [regress] [scale] pca
 *   gex:scvi    [hvg on the counts] [normalisation] [hvg on the normalised values] scvi
 *   gex:scanvi  [hvg on the counts] [normalisation] [hvg on the normalised values] scvi scanvi
 *   gex:resolvi [hvg on the counts] [normalisation] [hvg on the normalised values] resolvi
 *   gex:scviva  [hvg on the counts] [normalisation] [hvg on the normalised values] scvi scviva
 *   gex:banksy  [hvg on the counts] [normalisation] [hvg on the normalised values] banksy
 *   gex:bivi    [hvg on the counts] [normalisation] [hvg on the normalised values] bivi
 * where normalize: picks the normalisation (log1pnorm, or pearson_residuals or pflog, whose values are dense, so only a
 * selection on the counts goes with them), normalize: and select: leave steps out, select_on places the selection,
 * regress: adds the residual regression and scale: the scaling; the default is log1pnorm > hvg > the embedding, and for
 * the spatial routes every gene (ResolVI and scVIVA on the counts, BANKSY after log1pnorm). scVI, ResolVI and scVIVA
 * read the counts in the genes of the step before them, and biVI each gene's unspliced and spliced counts; scANVI
 * continues its run's scVI model, and scVIVA reads its embedding of each cell's neighbours. The spatial steps read the
 * cells' coordinates from the counts object, biVI the layers of the spliced and unspliced counts. A run that integrates
 * (integrate: harmony) gets its embedding here, and INTEGRATE corrects it.
 *
 * Every workflow's channels on one running example, with a glossary and an id trace: docs/developers/flow.md
 *
 *   STEP 1   SCANPY_HVG_BEFORE  once per HVG task on the counts (select_on counts): a gene mask (var['selected'],
 *                               no cells)
 *   STEP 2   SCANPY_LOG1PNORM   once per normalisation task, by its step (normalize): every gene, or those of its HVG
 *                               task's mask, normalised to a total count and log1p-transformed;
 *            SCANPY_PEARSONRESIDUALS  their analytic Pearson residuals, a dense X;
 *            SCANPY_PFLOG       their PFlog values (shifted centred log-ratio), a dense X
 *   STEP 3   SCANPY_HVG_AFTER   once per HVG task on the normalised values: the selected genes of its normalisation
 *                               task's object
 *   STEP 4   SCANPY_REGRESSOUT  once per regression task (regress: obs columns): the residuals of the matrix the step
 *                               before it wrote, a dense X; RAPIDSSINGLECELL_REGRESSOUT for the tasks whose engine is
 *                               gpu (regress_engine)
 *   STEP 5   SCANPY_SCALE       once per scaling task (scale: zscore or robust, within scale_by's groups): the
 *                               scaled values of the matrix the step before it wrote, a dense X
 *   STEP 6   SCANPY_PCA         once per PCA task, on what the step before it wrote, or on the counts;
 *            RAPIDSSINGLECELL_PCA for the tasks whose engine is gpu (pca_engine)
 *   STEP 7   SCVITOOLS_SCVI     once per scVI task, on the counts in the genes of the step before it, on its engine
 *                               (scvi_engine): a slim embedding and the trained model
 *   STEP 8   SCVITOOLS_SCANVI   once per scANVI task, from its scVI task's model and the same counts (scanvi_engine)
 *   STEP 9   SCVITOOLS_RESOLVI  once per ResolVI task, on the counts in the genes of the step before it, with the
 *                               cells' coordinates (resolvi_engine): a slim embedding and the trained model
 *   STEP 10  SCVITOOLS_SCVIVA   once per scVIVA task, from its scVI task's embedding and the same counts, with the
 *                               cells' coordinates (scviva_engine): a slim embedding and the trained model
 *   STEP 11  PYBANKSY_BANKSY    once per BANKSY task, on what the step before it wrote, with the cells' coordinates
 *   STEP 12  BIVI               once per biVI task, on the unspliced and spliced counts in the genes of the step before
 *                               it (bivi_engine): a slim embedding and the trained model
 *   STEP 13  back to runs       each run picks up its embedding task's files; each trained model goes out once
 *
 * Runs share tasks. Two runs whose parameters agree on a step, and on every step before it in the same order, get
 * the same task name for that step (planned in workflows/routes.nf, `nameTasks`). So each step first turns the runs
 * into tasks and drops the duplicates. A task joins what the step before it wrote by that task's id (many tasks to
 * one), or reads the counts object when it is its run's first step. Each output becomes a product: the task's id
 * (upstream, for the tasks after it), the matrix it wrote or the mask (selected), and the summaries of its chain up to
 * it. Step 13 hands each embedding task's output to every run that named it.
 *
 * Running example: examples/samplesheet.csv with examples/runs.yml, --multiome_mode all and --scib, on the pooled
 * dataset atlas.gex, where 5 runs and the scib baseline need 1 normalisation task, 2 HVG tasks and 4 PCA tasks, all on
 * the default chain log1pnorm > hvg > pca (so no SCANPY_HVG_BEFORE, regression, scaling or scvi-tools task; an entry
 * `route: gex:scvi` would add the run scvi, with the task atlas.gex.scvi on hvg-01's genes, the PCA's):
 *
 *   run           hvg_n_top_genes  pca_n_comps  tasks
 *   pca           5000             50           log1pnorm > hvg-01 > pca-01
 *   pca_grid-01   2000             30           log1pnorm > hvg-02 > pca-02
 *   pca_grid-02   2000             50           log1pnorm > hvg-02 > pca-03
 *   pca_grid-03   5000             30           log1pnorm > hvg-01 > pca-04
 *   pca_grid-04   5000             50           log1pnorm > hvg-01 > pca-01   the same values as pca, so the same tasks
 *   pca_baseline  5000             50           log1pnorm > hvg-01 > pca-01   scib's reference: the same values as pca
 */
workflow EMBED_GEX {
    take:
    runs: Channel<Run>  // 49: one per run and gex dataset, and the baselines of atlas.gex and atlas.shared.gex, e.g.
                        // atlas.gex.pca_grid-01

    main:
    // STEP 1: SCANPY_HVG_BEFORE, once per HVG task on the counts (a run whose first step is hvg)
    // before_tasks: record(id, adata, nnz, args), none on atlas.gex; a run with select_on counts would give one, e.g.
    // atlas.gex.hvg-03. Runs that share a task give the same record: unique keeps one.
    before_tasks = runs.filter { r -> r.steps[0] == 'hvg' }
        .map { r -> record(id: taskId(r, 'hvg'), adata: r.adata, nnz: r.nnz, args: hvgArgs(r.params)) }
        .unique()
    // before: record(id, selected, summary), one per task (atlas.gex.hvg-03.hvg.h5ad: every gene with
    // var['selected'], no cells)
    before = SCANPY_HVG_BEFORE(
        before_tasks.map { t -> record(id: t.id, nnz: t.nnz, adata: t.adata, normalized: null,
                                       scanpy_hvg_args: t.args, output_prefix: t.id) }
    )
    // masks: product record(upstream, matrix, selected, summaries), one per task: its gene mask, which the next step
    // of its runs joins by this task's id
    masks = before.map { o -> record(upstream: o.id, matrix: null, selected: o.selected, summaries: [o.summary]) }

    // STEP 2: SCANPY_LOG1PNORM, SCANPY_PEARSONRESIDUALS or SCANPY_PFLOG, once per normalisation task, by its step
    // norm_tasks: record(id, upstream, adata, nnz, step, args), 1 on atlas.gex: atlas.gex.log1pnorm, its runs' first
    // step (upstream null). After a selection on the counts, upstream is that HVG task, e.g. atlas.gex.hvg-03; a run
    // with normalize: pflog would give atlas.gex.pflog, after its HVG task on the counts.
    norm_tasks = runs.filter { r -> (r.params['normalize'] ?: 'none') != 'none' }
        .map { r ->
            def step = r.params['normalize']
            def args = step == 'pearson_residuals' ? pearsonResidualsArgs(r.params)
                : step == 'pflog' ? pflogArgs(r.params) : log1pnormArgs(r.params)
            record(id: taskId(r, step), upstream: upstreamId(r, step), adata: r.adata, nnz: r.nnz, step: step,
                   args: args)
        }
        .unique()
    // norm_inputs: record(id, adata, nnz, step, args, selected, summaries), 1 on atlas.gex: each task with its HVG
    // task's mask and summaries, joined by that task's id, or none of them for a first step
    norm_inputs = norm_tasks.filter { t -> t.upstream == null }
        .map { t -> record(id: t.id, adata: t.adata, nnz: t.nnz, step: t.step, args: t.args, selected: null,
                           summaries: []) }
        .mix(norm_tasks.filter { t -> t.upstream != null }.join(masks, by: 'upstream')
            .map { t -> record(id: t.id, adata: t.adata, nnz: t.nnz, step: t.step, args: t.args, selected: t.selected,
                               summaries: t.summaries) })
    // normalized: record(id, normalized, summary), 1 on atlas.gex: atlas.gex.log1pnorm
    // (atlas.gex.log1pnorm.log1pnorm.h5ad: every gene, X log-normalised), from the three modules
    log1pnormed = SCANPY_LOG1PNORM(
        norm_inputs.filter { t -> t.step == 'log1pnorm' }
            .map { t -> record(id: t.id, nnz: t.nnz, adata: t.adata, selected: t.selected,
                               scanpy_log1pnorm_args: t.args, output_prefix: t.id) }
    )
    pearson = SCANPY_PEARSONRESIDUALS(
        norm_inputs.filter { t -> t.step == 'pearson_residuals' }
            .map { t -> record(id: t.id, nnz: t.nnz, adata: t.adata, selected: t.selected,
                               scanpy_pearsonresiduals_args: t.args, output_prefix: t.id) }
    )
    pflogged = SCANPY_PFLOG(
        norm_inputs.filter { t -> t.step == 'pflog' }
            .map { t -> record(id: t.id, nnz: t.nnz, adata: t.adata, selected: t.selected, scanpy_pflog_args: t.args,
                               output_prefix: t.id) }
    )
    normalized = log1pnormed.mix(pearson).mix(pflogged)
    // matrices: product, 1 on atlas.gex: atlas.gex.log1pnorm's object, its output joined back on its input by id
    matrices = norm_inputs.join(normalized.map { o -> record(id: o.id, normalized: o.normalized, summary: o.summary) },
                                by: 'id')
        .map { t -> record(upstream: t.id, matrix: t.normalized, selected: null, summaries: t.summaries + [t.summary]) }

    // STEP 3: SCANPY_HVG_AFTER, once per HVG task on the normalised values
    // after_tasks: record(id, upstream, adata, nnz, args), 2 on atlas.gex, e.g. atlas.gex.hvg-02, whose upstream is
    // atlas.gex.log1pnorm
    after_tasks = runs.filter { r -> 'hvg' in r.steps && r.steps[0] != 'hvg' }
        .map { r -> record(id: taskId(r, 'hvg'), upstream: upstreamId(r, 'hvg'), adata: r.adata, nnz: r.nnz,
                           args: hvgArgs(r.params)) }
        .unique()
    // after_inputs: each task with its normalisation task's product, joined by that task's id (many to one)
    after_inputs = after_tasks.join(matrices, by: 'upstream')
    // after: record(id, selected, summary), 2 on atlas.gex, e.g. atlas.gex.hvg-02 (atlas.gex.hvg-02.hvg.h5ad:
    // the 2,000 selected genes of atlas.gex.log1pnorm's object)
    after = SCANPY_HVG_AFTER(
        after_inputs.map { t -> record(id: t.id, nnz: t.nnz, adata: t.adata, normalized: t.matrix,
                                       scanpy_hvg_args: t.args, output_prefix: t.id) }
    )
    // subsets: product, 2 on atlas.gex, e.g. atlas.gex.hvg-02's genes, its output joined back on its input by id
    subsets = after_inputs.join(after.map { o -> record(id: o.id, subset: o.selected, summary: o.summary) }, by: 'id')
        .map { t -> record(upstream: t.id, matrix: t.subset, selected: null, summaries: t.summaries + [t.summary]) }

    // STEP 4: SCANPY_REGRESSOUT or RAPIDSSINGLECELL_REGRESSOUT, once per regression task, by its engine
    // regress_tasks: record(id, upstream, adata, nnz, args, engine), none on atlas.gex; a run with regress:
    // total_counts would give one, e.g. atlas.gex.regress, whose upstream is atlas.gex.hvg-01
    regress_tasks = runs.filter { r -> 'regress' in r.steps }
        .map { r -> record(id: taskId(r, 'regress'), upstream: upstreamId(r, 'regress'), adata: r.adata, nnz: r.nnz,
                           args: regressArgs(r.params), engine: r.params['regress_engine']) }
        .unique()
    // regress_inputs: each task with the product of the step before it, joined by that task's id, or none for a run
    // whose first step is the regression (it reads the counts)
    regress_inputs = regress_tasks.filter { t -> t.upstream == null }
        .map { t -> record(id: t.id, adata: t.adata, nnz: t.nnz, args: t.args, engine: t.engine, matrix: null,
                           selected: null, summaries: []) }
        .mix(regress_tasks.filter { t -> t.upstream != null }.join(masks.mix(matrices).mix(subsets), by: 'upstream')
            .map { t -> record(id: t.id, adata: t.adata, nnz: t.nnz, args: t.args, engine: t.engine, matrix: t.matrix,
                               selected: t.selected, summaries: t.summaries) })
    // regressed_out: record(id, regressed, summary), e.g. atlas.gex.regress (atlas.gex.regress.regress.h5ad: the
    // residuals of hvg-01's genes, dense), from the CPU tasks and the GPU ones
    regressed_cpu = SCANPY_REGRESSOUT(
        regress_inputs.filter { t -> t.engine != 'gpu' }
            .map { t -> record(id: t.id, nnz: t.nnz, adata: t.adata, matrix: t.matrix, selected: t.selected,
                               scanpy_regressout_args: t.args, output_prefix: t.id) }
    )
    regressed_gpu = RAPIDSSINGLECELL_REGRESSOUT(
        regress_inputs.filter { t -> t.engine == 'gpu' }
            .map { t -> record(id: t.id, nnz: t.nnz, adata: t.adata, matrix: t.matrix, selected: t.selected,
                               rapidssinglecell_regressout_args: t.args, output_prefix: t.id) }
    )
    // residuals: product, e.g. atlas.gex.regress's residuals, its output joined back on its input by id
    residuals = regress_inputs.join(regressed_cpu.mix(regressed_gpu)
                                        .map { o -> record(id: o.id, regressed: o.regressed, summary: o.summary) },
                                    by: 'id')
        .map { t -> record(upstream: t.id, matrix: t.regressed, selected: null, summaries: t.summaries + [t.summary]) }

    // STEP 5: SCANPY_SCALE, once per scaling task
    // scale_tasks: record(id, upstream, adata, nnz, args), none on atlas.gex; a run with scale: robust would give one,
    // e.g. atlas.gex.scale, whose upstream is atlas.gex.hvg-01
    scale_tasks = runs.filter { r -> 'scale' in r.steps }
        .map { r -> record(id: taskId(r, 'scale'), upstream: upstreamId(r, 'scale'), adata: r.adata, nnz: r.nnz,
                           args: scaleArgs(r.params)) }
        .unique()
    // scale_inputs: each task with the product of the step before it, joined by that task's id, or none for a run
    // whose first step is the scaling (it reads the counts)
    scale_inputs = scale_tasks.filter { t -> t.upstream == null }
        .map { t -> record(id: t.id, adata: t.adata, nnz: t.nnz, args: t.args, matrix: null, selected: null,
                           summaries: []) }
        .mix(scale_tasks.filter { t -> t.upstream != null }
            .join(masks.mix(matrices).mix(subsets).mix(residuals), by: 'upstream')
            .map { t -> record(id: t.id, adata: t.adata, nnz: t.nnz, args: t.args, matrix: t.matrix,
                               selected: t.selected, summaries: t.summaries) })
    // scaled_out: record(id, scaled, summary), e.g. atlas.gex.scale (atlas.gex.scale.scale.h5ad: hvg-01's genes,
    // scaled, dense)
    scaled_out = SCANPY_SCALE(
        scale_inputs.map { t -> record(id: t.id, nnz: t.nnz, adata: t.adata, matrix: t.matrix, selected: t.selected,
                                       scanpy_scale_args: t.args, output_prefix: t.id) }
    )
    // scaled: product, e.g. atlas.gex.scale's scaled values, its output joined back on its input by id
    scaled = scale_inputs.join(scaled_out.map { o -> record(id: o.id, scaled: o.scaled, summary: o.summary) },
                               by: 'id')
        .map { t -> record(upstream: t.id, matrix: t.scaled, selected: null, summaries: t.summaries + [t.summary]) }

    // STEP 6: SCANPY_PCA or RAPIDSSINGLECELL_PCA, once per PCA task, by its engine
    // pca_tasks: record(id, upstream, adata, nnz, args, engine), 4 on atlas.gex, e.g. atlas.gex.pca-02, whose
    // upstream is atlas.gex.hvg-02
    pca_tasks = runs.filter { r -> 'pca' in r.steps }
        .map { r -> record(id: taskId(r, 'pca'), upstream: upstreamId(r, 'pca'), adata: r.adata, nnz: r.nnz,
                           args: pcaArgs(r.params), engine: r.params['pca_engine']) }
        .unique()
    // pca_inputs: record(id, upstream, adata, nnz, args, engine, matrix, selected, summaries), 4 on atlas.gex: each
    // task with the product of the step before it (a mask, a normalised object, its selected genes, their residuals
    // or their scaled values), joined by that task's id, or none for a run whose only step is PCA (normalize none,
    // select none)
    pca_inputs = pca_tasks.filter { t -> t.upstream == null }
        .map { t -> record(id: t.id, upstream: null, adata: t.adata, nnz: t.nnz, args: t.args, engine: t.engine,
                           matrix: null, selected: null, summaries: []) }
        .mix(pca_tasks.filter { t -> t.upstream != null }
            .join(masks.mix(matrices).mix(subsets).mix(residuals).mix(scaled), by: 'upstream')
            .map { t -> record(id: t.id, upstream: t.upstream, adata: t.adata, nnz: t.nnz, args: t.args,
                               engine: t.engine, matrix: t.matrix, selected: t.selected, summaries: t.summaries) })
    // pca: record(id, embedding, summary), 4 on atlas.gex, e.g. atlas.gex.pca-02 (atlas.gex.pca-02.pca.h5ad:
    // cell names, obsm['X_pca'], the genes with varm['PCs']), on the product's matrix, else the counts object (with
    // the mask, if any): the CPU tasks' outputs and the GPU tasks' (none on atlas.gex, where pca_engine is cpu)
    pca_cpu = SCANPY_PCA(
        pca_inputs.filter { t -> t.engine != 'gpu' }
            .map { t -> record(id: t.id, nnz: t.nnz, adata: t.matrix ?: t.adata, selected: t.selected,
                               scanpy_pca_args: t.args, output_prefix: t.id) }
    )
    pca_gpu = RAPIDSSINGLECELL_PCA(
        pca_inputs.filter { t -> t.engine == 'gpu' }
            .map { t -> record(id: t.id, nnz: t.nnz, adata: t.matrix ?: t.adata, selected: t.selected,
                               rapidssinglecell_pca_args: t.args, output_prefix: t.id) }
    )
    pca = pca_cpu.mix(pca_gpu)
    // pca_embedded: record(task, embedding, summaries, processed, processed_task, selected), 4 on atlas.gex, e.g.
    // atlas.gex.pca-02: its output joined back on its input by id, with the matrix it read and the task that wrote it
    // (atlas.gex.hvg-02), none when it read the counts, and the mask it read the matrix through, if any
    pca_embedded = pca_inputs.join(pca.map { o -> record(id: o.id, embedding: o.embedding, summary: o.summary) },
                                   by: 'id')
        .map { t -> record(task: t.id, embedding: t.embedding, summaries: t.summaries + [t.summary],
                           processed: t.matrix, processed_task: t.matrix ? t.upstream : null,
                           selected: t.selected) }

    // STEP 7: SCVITOOLS_SCVI, once per scVI task, on its engine
    // scvi_tasks: record(id, name, dir, dataset, upstream, adata, nnz, args, engine), none on atlas.gex; an entry
    // `route: gex:scvi` would give one, atlas.gex.scvi, whose upstream is atlas.gex.hvg-01
    scvi_tasks = runs.filter { r -> 'scvi' in r.steps }
        .map { r -> record(id: taskId(r, 'scvi'), name: r.tasks['scvi'], dir: r.dir, dataset: r.dataset,
                           upstream: upstreamId(r, 'scvi'), adata: r.adata, nnz: r.nnz, args: scviArgs(r.params),
                           engine: r.params['scvi_engine']) }
        .unique()
    // scvi_inputs: each task with the product of the step before it (a mask, or a matrix whose genes it reads the
    // counts of), joined by that task's id, or none when scVI is its runs' only step (every gene)
    scvi_inputs = scvi_tasks.filter { t -> t.upstream == null }
        .map { t -> record(id: t.id, name: t.name, dir: t.dir, dataset: t.dataset, upstream: null, adata: t.adata,
                           nnz: t.nnz, args: t.args, engine: t.engine, matrix: null, selected: null, summaries: []) }
        .mix(scvi_tasks.filter { t -> t.upstream != null }.join(masks.mix(matrices).mix(subsets), by: 'upstream')
            .map { t -> record(id: t.id, name: t.name, dir: t.dir, dataset: t.dataset, upstream: t.upstream,
                               adata: t.adata, nnz: t.nnz, args: t.args, engine: t.engine, matrix: t.matrix,
                               selected: t.selected, summaries: t.summaries) })
    // scvi: record(id, embedding, model, summary), e.g. atlas.gex.scvi (atlas.gex.scvi.scvi.h5ad: cell names,
    // obsm['X_scvi']; atlas.gex.scvi.scvi.model/)
    scvi = SCVITOOLS_SCVI(
        scvi_inputs.map { t -> record(id: t.id, engine: t.engine, nnz: t.nnz, adata: t.adata, features: t.matrix,
                                      selected: t.selected, scvitools_scvi_args: t.args, output_prefix: t.id) }
    )
    // scvi_trained: product record(upstream, model, matrix, matrix_task, selected, summaries) and the embedding's
    // fields, one per task: its output joined back on its input by id; scANVI joins it by this task's id
    scvi_trained = scvi_inputs.join(scvi.map { o -> record(id: o.id, embedding: o.embedding, model: o.model,
                                                            summary: o.summary) }, by: 'id')
        .map { t -> record(upstream: t.id, name: t.name, dir: t.dir, dataset: t.dataset, embedding: t.embedding,
                           model: t.model, matrix: t.matrix, matrix_task: t.matrix ? t.upstream : null,
                           selected: t.selected, summaries: t.summaries + [t.summary]) }

    // STEP 8: SCVITOOLS_SCANVI, once per scANVI task, from its scVI task's model, on its engine
    // scanvi_tasks: record(id, name, dir, dataset, upstream, adata, nnz, args, engine), e.g. atlas.gex.scanvi, whose
    // upstream is its scVI task, atlas.gex.scvi
    scanvi_tasks = runs.filter { r -> 'scanvi' in r.steps }
        .map { r -> record(id: taskId(r, 'scanvi'), name: r.tasks['scanvi'], dir: r.dir, dataset: r.dataset,
                           upstream: upstreamId(r, 'scanvi'), adata: r.adata, nnz: r.nnz, args: scanviArgs(r.params),
                           engine: r.params['scanvi_engine']) }
        .unique()
    // scanvi_inputs: each task with its scVI task's model (scvi_model), the genes that model read and its summaries
    scanvi_inputs = scanvi_tasks.join(
        scvi_trained.map { t -> record(upstream: t.upstream, scvi_model: t.model, matrix: t.matrix,
                                       matrix_task: t.matrix_task, selected: t.selected, summaries: t.summaries) },
        by: 'upstream')
    // scanvi: record(id, embedding, model, summary), e.g. atlas.gex.scanvi (atlas.gex.scanvi.scanvi.h5ad,
    // atlas.gex.scanvi.scanvi.model/)
    scanvi = SCVITOOLS_SCANVI(
        scanvi_inputs.map { t -> record(id: t.id, engine: t.engine, nnz: t.nnz, adata: t.adata, features: t.matrix,
                                        selected: t.selected, model: t.scvi_model, scvitools_scanvi_args: t.args,
                                        output_prefix: t.id) }
    )
    scanvi_trained = scanvi_inputs.join(scanvi.map { o -> record(id: o.id, embedding: o.embedding, model: o.model,
                                                                  summary: o.summary) }, by: 'id')

    // STEP 9: SCVITOOLS_RESOLVI, once per ResolVI task, on its engine
    // resolvi_tasks: record(id, name, dir, dataset, upstream, adata, nnz, args, engine), none on atlas.gex; an entry
    // `route: gex:resolvi` on a spatial dataset would give one, e.g. tissue.gex.resolvi, whose upstream is null (every
    // gene's counts)
    resolvi_tasks = runs.filter { r -> 'resolvi' in r.steps }
        .map { r -> record(id: taskId(r, 'resolvi'), name: r.tasks['resolvi'], dir: r.dir, dataset: r.dataset,
                           upstream: upstreamId(r, 'resolvi'), adata: r.adata, nnz: r.nnz,
                           args: resolviArgs(r.params), engine: r.params['resolvi_engine']) }
        .unique()
    // resolvi_inputs: each task with the product of the step before it (a mask, or a matrix whose genes it reads the
    // counts of), joined by that task's id, or none when ResolVI is its runs' only step (every gene)
    resolvi_inputs = resolvi_tasks.filter { t -> t.upstream == null }
        .map { t -> record(id: t.id, name: t.name, dir: t.dir, dataset: t.dataset, upstream: null, adata: t.adata,
                           nnz: t.nnz, args: t.args, engine: t.engine, matrix: null, selected: null, summaries: []) }
        .mix(resolvi_tasks.filter { t -> t.upstream != null }.join(masks.mix(matrices).mix(subsets), by: 'upstream')
            .map { t -> record(id: t.id, name: t.name, dir: t.dir, dataset: t.dataset, upstream: t.upstream,
                               adata: t.adata, nnz: t.nnz, args: t.args, engine: t.engine, matrix: t.matrix,
                               selected: t.selected, summaries: t.summaries) })
    // resolvi: record(id, embedding, model, summary), e.g. tissue.gex.resolvi (tissue.gex.resolvi.resolvi.h5ad: cell
    // names, obsm['X_resolvi']; tissue.gex.resolvi.resolvi.model/)
    resolvi = SCVITOOLS_RESOLVI(
        resolvi_inputs.map { t -> record(id: t.id, engine: t.engine, nnz: t.nnz, adata: t.adata, features: t.matrix,
                                         selected: t.selected, scvitools_resolvi_args: t.args, output_prefix: t.id) }
    )
    // resolvi_trained: each task's output joined back on its input by id
    resolvi_trained = resolvi_inputs.join(resolvi.map { o -> record(id: o.id, embedding: o.embedding, model: o.model,
                                                                     summary: o.summary) }, by: 'id')

    // STEP 10: SCVITOOLS_SCVIVA, once per scVIVA task, from its scVI task's embedding, on its engine
    // scviva_tasks: record(id, name, dir, dataset, upstream, adata, nnz, args, engine), e.g. tissue.gex.scviva, whose
    // upstream is its scVI task, tissue.gex.scvi
    scviva_tasks = runs.filter { r -> 'scviva' in r.steps }
        .map { r -> record(id: taskId(r, 'scviva'), name: r.tasks['scviva'], dir: r.dir, dataset: r.dataset,
                           upstream: upstreamId(r, 'scviva'), adata: r.adata, nnz: r.nnz, args: scvivaArgs(r.params),
                           engine: r.params['scviva_engine']) }
        .unique()
    // scviva_inputs: each task with its scVI task's embedding (expression), the genes that model read and its
    // summaries
    scviva_inputs = scviva_tasks.join(
        scvi_trained.map { t -> record(upstream: t.upstream, expression: t.embedding, matrix: t.matrix,
                                       matrix_task: t.matrix_task, selected: t.selected, summaries: t.summaries) },
        by: 'upstream')
    // scviva: record(id, embedding, model, summary), e.g. tissue.gex.scviva (tissue.gex.scviva.scviva.h5ad,
    // tissue.gex.scviva.scviva.model/)
    scviva = SCVITOOLS_SCVIVA(
        scviva_inputs.map { t -> record(id: t.id, engine: t.engine, nnz: t.nnz, adata: t.adata, features: t.matrix,
                                        selected: t.selected, expression: t.expression,
                                        scvitools_scviva_args: t.args, output_prefix: t.id) }
    )
    scviva_trained = scviva_inputs.join(scviva.map { o -> record(id: o.id, embedding: o.embedding, model: o.model,
                                                                  summary: o.summary) }, by: 'id')

    // STEP 11: PYBANKSY_BANKSY, once per BANKSY task
    // banksy_tasks: record(id, upstream, adata, nnz, args), e.g. tissue.gex.banksy, whose upstream is
    // tissue.gex.log1pnorm
    banksy_tasks = runs.filter { r -> 'banksy' in r.steps }
        .map { r -> record(id: taskId(r, 'banksy'), upstream: upstreamId(r, 'banksy'), adata: r.adata, nnz: r.nnz,
                           args: banksyArgs(r.params)) }
        .unique()
    // banksy_inputs: each task with the product of the step before it (a mask, a normalised object or its selected
    // genes), joined by that task's id, or none for a run whose only step is BANKSY (the counts)
    banksy_inputs = banksy_tasks.filter { t -> t.upstream == null }
        .map { t -> record(id: t.id, upstream: null, adata: t.adata, nnz: t.nnz, args: t.args, matrix: null,
                           selected: null, summaries: []) }
        .mix(banksy_tasks.filter { t -> t.upstream != null }.join(masks.mix(matrices).mix(subsets), by: 'upstream')
            .map { t -> record(id: t.id, upstream: t.upstream, adata: t.adata, nnz: t.nnz, args: t.args,
                               matrix: t.matrix, selected: t.selected, summaries: t.summaries) })
    // banksy: record(id, embedding, summary), e.g. tissue.gex.banksy (tissue.gex.banksy.banksy.h5ad: cell names,
    // obsm['X_banksy']), on the product's matrix, else the counts object, with the coordinates of the counts object
    banksy = PYBANKSY_BANKSY(
        banksy_inputs.map { t -> record(id: t.id, nnz: t.nnz, adata: t.matrix ?: t.adata, selected: t.selected,
                                        coordinates: t.adata, pybanksy_banksy_args: t.args, output_prefix: t.id) }
    )
    // banksy_embedded: each task's output joined back on its input by id, with the matrix it read and the task that
    // wrote it, as for the PCA
    banksy_embedded = banksy_inputs.join(banksy.map { o -> record(id: o.id, embedding: o.embedding,
                                                                   summary: o.summary) }, by: 'id')
        .map { t -> record(task: t.id, embedding: t.embedding, summaries: t.summaries + [t.summary],
                           processed: t.matrix, processed_task: t.matrix ? t.upstream : null,
                           selected: t.selected) }

    // STEP 12: BIVI, once per biVI task, on its engine
    // bivi_tasks: record(id, name, dir, dataset, upstream, adata, nnz, args, engine), none on atlas.gex; an entry
    // `route: gex:bivi` on a dataset with spliced and unspliced counts would give one, atlas.gex.bivi, whose upstream
    // is atlas.gex.hvg-01
    bivi_tasks = runs.filter { r -> 'bivi' in r.steps }
        .map { r -> record(id: taskId(r, 'bivi'), name: r.tasks['bivi'], dir: r.dir, dataset: r.dataset,
                           upstream: upstreamId(r, 'bivi'), adata: r.adata, nnz: r.nnz, args: biviArgs(r.params),
                           engine: r.params['bivi_engine']) }
        .unique()
    // bivi_inputs: each task with the product of the step before it (a mask, or a matrix whose genes it reads the
    // counts of), joined by that task's id, or none when biVI is its runs' only step (every gene)
    bivi_inputs = bivi_tasks.filter { t -> t.upstream == null }
        .map { t -> record(id: t.id, name: t.name, dir: t.dir, dataset: t.dataset, upstream: null, adata: t.adata,
                           nnz: t.nnz, args: t.args, engine: t.engine, matrix: null, selected: null, summaries: []) }
        .mix(bivi_tasks.filter { t -> t.upstream != null }.join(masks.mix(matrices).mix(subsets), by: 'upstream')
            .map { t -> record(id: t.id, name: t.name, dir: t.dir, dataset: t.dataset, upstream: t.upstream,
                               adata: t.adata, nnz: t.nnz, args: t.args, engine: t.engine, matrix: t.matrix,
                               selected: t.selected, summaries: t.summaries) })
    // bivi: record(id, embedding, model, summary), e.g. atlas.gex.bivi (atlas.gex.bivi.bivi.h5ad: cell names,
    // obsm['X_bivi']; atlas.gex.bivi.bivi.model/)
    bivi = BIVI(
        bivi_inputs.map { t -> record(id: t.id, engine: t.engine, nnz: t.nnz, adata: t.adata, features: t.matrix,
                                      selected: t.selected, bivi_args: t.args, output_prefix: t.id) }
    )
    // bivi_trained: each task's output joined back on its input by id
    bivi_trained = bivi_inputs.join(bivi.map { o -> record(id: o.id, embedding: o.embedding, model: o.model,
                                                            summary: o.summary) }, by: 'id')

    // embedded: record(task, embedding, summaries, processed, processed_task, selected), one per embedding task: the
    // PCAs and BANKSY's, and the scVI, scANVI, ResolVI, scVIVA and biVI tasks with the matrix whose genes they read
    // (processed: they read its counts)
    embedded = pca_embedded
        .mix(banksy_embedded)
        .mix(scvi_trained.map { t -> record(task: t.upstream, embedding: t.embedding, summaries: t.summaries,
                                            processed: t.matrix, processed_task: t.matrix_task,
                                            selected: t.selected) })
        .mix(scanvi_trained.map { t -> record(task: t.id, embedding: t.embedding, summaries: t.summaries + [t.summary],
                                              processed: t.matrix, processed_task: t.matrix_task,
                                              selected: t.selected) })
        .mix(resolvi_trained.map { t -> record(task: t.id, embedding: t.embedding,
                                               summaries: t.summaries + [t.summary], processed: t.matrix,
                                               processed_task: t.matrix ? t.upstream : null, selected: t.selected) })
        .mix(scviva_trained.map { t -> record(task: t.id, embedding: t.embedding, summaries: t.summaries + [t.summary],
                                              processed: t.matrix, processed_task: t.matrix_task,
                                              selected: t.selected) })
        .mix(bivi_trained.map { t -> record(task: t.id, embedding: t.embedding, summaries: t.summaries + [t.summary],
                                            processed: t.matrix, processed_task: t.matrix ? t.upstream : null,
                                            selected: t.selected) })

    emit:
    // STEP 13. Channel<Embedding>, 33, e.g. atlas.gex.pca_grid-01: each run with its embedding task's files, its
    // chain's summaries and the matrix it read, joined by task id (many runs to one task: pca, pca_grid-04 and
    // pca_baseline get atlas.gex.pca-01's)
    embeddings: Channel<Embedding> = runs
        .map { r -> record(task: taskId(r, routeEmbedding()[r.route]), id: r.id, run: r.run, dataset: r.dataset,
                           unit: r.unit,
                           modality: r.modality, dir: r.dir, route: r.route, steps: r.steps, tasks: r.tasks,
                           params: r.params, adata: r.adata, nnz: r.nnz, n_batches: r.n_batches,
                           n_labels: r.n_labels, n_runs: r.n_runs) }
        .join(embedded, by: 'task')
        .map { e -> record(id: e.id, run: e.run, dataset: e.dataset, unit: e.unit, modality: e.modality, dir: e.dir,
                           route: e.route, steps: e.steps, tasks: e.tasks, task: e.task,
                           key: "X_${routeEmbedding()[e.route]}",
                           embedding: e.embedding, summaries: e.summaries,
                           processed: e.processed, processed_task: e.processed_task, selected: e.selected, graph: null,
                           params: e.params,
                           adata: e.adata, nnz: e.nnz, n_batches: e.n_batches, n_labels: e.n_labels,
                           n_runs: e.n_runs) }
    // Channel<Model>, none on atlas.gex, e.g. atlas.gex.scvi: each trained model, once per task
    models: Channel<Model> = scvi_trained
        .map { t -> record(id: t.upstream, dataset: t.dataset, dir: t.dir, task: t.name, step: 'scvi', model: t.model) }
        .mix(scanvi_trained.map { t -> record(id: t.id, dataset: t.dataset, dir: t.dir, task: t.name, step: 'scanvi',
                                              model: t.model) })
        .mix(resolvi_trained.map { t -> record(id: t.id, dataset: t.dataset, dir: t.dir, task: t.name,
                                               step: 'resolvi', model: t.model) })
        .mix(scviva_trained.map { t -> record(id: t.id, dataset: t.dataset, dir: t.dir, task: t.name, step: 'scviva',
                                              model: t.model) })
        .mix(bivi_trained.map { t -> record(id: t.id, dataset: t.dataset, dir: t.dir, task: t.name, step: 'bivi',
                                            model: t.model) })
}

// A run's task id for one step: its dataset's id, then the step's task name from the run's `tasks` map.
// Task names repeat across datasets (every dataset has a log1pnorm), so the dataset makes the id unique.
//   taskId(run, 'pca') on the run pca_grid-01 of atlas.gex  ->  'atlas.gex' + '.' + 'pca-02'  ->  'atlas.gex.pca-02'
def taskId(run: Run, step: String) -> String {
    return "${run.dataset}.${run.tasks[step]}"
}

// The task id of the step before a run's step, whose output it reads, or null for its first step
//   upstreamId(run, 'pca') on the run pca_grid-01 of atlas.gex   ->  'atlas.gex.hvg-02'
//   upstreamId(run, 'log1pnorm') on the same run                 ->  null
def upstreamId(run: Run, step: String) -> String? {
    def before = stepBefore(run.steps, step)
    return before ? taskId(run, before) : null
}
