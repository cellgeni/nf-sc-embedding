nextflow.enable.types = true

/*
 * Pipeline records, in the order the pipeline creates them (docs/developers/architecture.md, "Records" has the id table). Each
 * record's fields are documented here, once; the workflows only say which record a channel holds. Modules declare
 * their own records inline.
 */

// One samplesheet row (assets/schema_input.json): a sample's input objects, the dataset they go into (empty: a
// dataset of its own, named after the id), its cell metadata CSV, and for a one-row dataset the obs column to cut it
// into one dataset per value
record Row {
    id: String
    dataset: String?
    gex: Path?
    atac: Path?
    metadata: Path?
    split_by: String?
}

// One row of the embeddings sheet (--embeddings, assets/schema_embeddings.json), as given: obsm[key] of the file
// `embeddings` (an .h5ad or .zarr) is an embedding named `run` of the dataset <name>.<modality>, whose counts object
// is `adata`. route says how it was made (empty: external), dir is the dataset's folder (empty: from its name) and
// params the run's parameters, key=value pairs joined by ';' (empty: none). A previous run's index/embeddings.csv is
// such a sheet: its other columns are ignored.
record EmbeddingInput {
    dataset: String
    modality: String
    run: String
    key: String
    embeddings: Path
    adata: Path
    route: String?
    dir: String?
    params: String?
}

// An embedding of the embeddings sheet, resolved (importedOf in main.nf): its id <dataset>.<run>, its dataset's name
// (without .<modality>, and without .shared for a dataset of shared cells), its unit (the folder's id: <name>.shared
// for the two datasets of a shared folder, else the dataset), route, folder and parameters, n_rows, the number of rows
// of its dataset, and n_runs, the number of rows of its unit
record Imported {
    id: String
    dataset: String
    name: String
    unit: String
    modality: String
    run: String
    route: String
    dir: String
    key: String
    embeddings: Path
    adata: Path
    params: Map<String, String>
    n_rows: Integer
    n_runs: Integer
}

// One run of the runs sheet, before it meets a dataset: a route with one set of resolved parameters (every
// parameter its steps read, as strings, engines resolved to cpu or gpu). `datasets` holds the sheet's glob patterns
// (empty: every dataset of the modality); `tasks` maps each step to its task name, shared by every run that resolves
// the step's parameters, and those of the steps before it, to the same values.
record RunSpec {
    run: String
    route: String
    modality: String
    datasets: List<String>
    steps: List<String>
    params: Map<String, String>
    tasks: Map<String, String>
}

// One row's file of one modality, as a member of its dataset: dataset = <name>.<modality>, assay =
// <sample>.<modality>. `position` is the row's place in the samplesheet: a pooled dataset's members are
// concatenated in that order. `dir` is the folder of the dataset's own-cell runs under --outdir, which every later
// record carries: <dataset>[/<modality>], or for a row without a dataset [samples/]<id>[/<modality>] (samples/ only
// when the samplesheet also names datasets, the modality level only when the dataset's rows give both modalities);
// null when the dataset is not run on its own cells (--multiome_mode shared, a dataset with both modalities).
// `shared` is the folder of its shared-cell runs, <dataset> or [samples/]<id>, or null when it has none
// (--multiome_mode independent, one modality, or no sample with both). A split part adds /<value> to both.
record Member {
    dataset: String
    name: String
    assay: String
    sample: String
    modality: String
    source: Path
    metadata: Path?
    split_by: String?
    position: Integer
    dir: String?
    shared: String?
}

// One modality of one sample, ingested once however many datasets it is in (converted, cells renamed, metadata
// attached, or the input as it is); id = <sample>.<modality>
record Assay {
    id: String
    adata: Path
}

// The cells one set of embeddings is computed on; id = <name>.<modality>, where a split part's name is
// <name>.<value>, or <name>.shared.<modality> for the cells both modalities share (SHARED). unit is the id of its
// folder, the cells that ASSEMBLE, VISUALISE and EVALUATE gather the runs of: the dataset itself, or <name>.shared for
// the two datasets of a shared folder. dir and shared are its Members' (a shared dataset's dir is its unit's folder,
// and its shared is null); a dataset whose dir is null is only the input of its shared one. n_batches counts the
// values of the --batch_key column (1 without it); nnz, the stored values of the largest matrix, sizes the memory of
// the steps that load it; n_labels counts the distinct labels of the --label_key column among the cells with one (0
// without it); n_spatial_dims counts the columns of the cells' coordinates, obsm[--spatial_key] (0 without them: the
// spatial routes refuse the dataset); elements lists its cells-by-features matrices (X, raw/X, layers/<name>: the
// routes that read the spliced and unspliced counts refuse a dataset without theirs); summary is ANNDATA_INSPECT's.
record Dataset {
    id: String
    name: String
    unit: String
    modality: String
    samples: List<String>
    dir: String?
    shared: String?
    adata: Path
    n_obs: Integer
    n_batches: Integer
    n_labels: Integer
    n_spatial_dims: Integer
    elements: List<String>
    nnz: Long
    summary: Path
}

// One run on one dataset; id = <dataset>.<run>. It carries what later steps need from its dataset (unit, adata, nnz,
// n_batches, n_labels) and how many runs its unit has (n_runs, both modalities' and the multiome runs in a shared
// folder): steps that gather a unit's runs go on as soon as that many have arrived. steps, tasks and params come from
// its RunSpec. A multiome run (modality multiome) is a run of its shared folder's gex dataset (dataset
// <name>.shared.gex, adata its counts object), and its params name its two input runs (gex_run, atac_run).
record Run {
    id: String
    run: String
    dataset: String
    unit: String
    modality: String
    dir: String
    route: String
    steps: List<String>
    tasks: Map<String, String>
    params: Map<String, String>
    adata: Path
    nnz: Long
    n_batches: Integer
    n_labels: Integer
    n_runs: Integer
}

// The embedding a run produced, with its run's dataset fields. key is the obsm key inside the slim object
// (X_<step>), task the id of the task that computed it (<dataset>.<task name>, shared by runs that resolve to the
// same parameters: the integration's when the run integrates, else the embedding's), steps the run's steps in order
// and tasks their task names (its RunSpec's), summaries the step summaries of its tasks in that order (e.g.
// log1pnorm, hvg, pca, harmony), params the run's resolved parameters (its RunSpec's). processed is the matrix the
// route's embedding step read, written by the task processed_task (the step before it), or null when it read the
// counts object; selected is the feature mask it read that matrix through (a selection on the counts that no
// normalisation followed), else null. A generative model (scvi, scanvi, peakvi) reads the counts in the features of
// processed (or of selected). graph is a kNN graph the embedding step made itself (WNN's), which NEIGHBORS
// takes instead of computing one, else null. An embedding from the embeddings sheet (FROM_EMBEDDINGS) is
// obsm['X_<run>'] of its dataset's slim object of imported embeddings, its task is its own id, and it has no steps,
// tasks, summaries, parameters, processed matrix, mask or graph.
record Embedding {
    id: String
    run: String
    dataset: String
    unit: String
    modality: String
    dir: String
    route: String
    steps: List<String>
    tasks: Map<String, String>
    task: String
    key: String
    embedding: Path
    summaries: List<Path>
    processed: Path?
    processed_task: String?
    selected: Path?
    graph: Path?
    params: Map<String, String>
    adata: Path
    nnz: Long
    n_batches: Integer
    n_labels: Integer
    n_runs: Integer
}

// The kNN graph of one run's embedding: graph is a slim object with the cell names, obsp connectivities and
// distances and uns['neighbors'], computed once per embedding task (task: <embedding_task>.neighbors, shared by the
// runs of that task) with params (neighbors_n_neighbors, and neighbors_engine resolved to cpu or gpu); summary is its
// step summary. It carries the run's embedding (embedding_task, key, embedding), which UMAP reads with it (t-SNE
// reads the embedding alone), and what
// later steps need from the run's dataset (unit, modality, adata, nnz, n_batches, n_runs).
record Neighbors {
    id: String
    run: String
    dataset: String
    unit: String
    modality: String
    dir: String
    embedding_task: String
    key: String
    embedding: Path
    task: String
    graph: Path
    summary: Path
    params: Map<String, String>
    adata: Path
    nnz: Long
    n_batches: Integer
    n_runs: Integer
}

// A low-dimensional visualisation of one run's embedding (method umap or tsne; id <run id>.<method>), computed once
// per embedding task (task: <embedding_task>.<method>): coords is a slim object with obsm['X_<method>'], a UMAP drawn
// from the run's kNN graph with params (umap_min_dist, seed, and umap_engine resolved to cpu or gpu) or a t-SNE of the
// embedding (tsne_perplexity, seed, tsne_engine), and summary its step summary, with what ASSEMBLE and the figures
// need from the run (run; key, the embedding's obsm key; unit; modality, as a shared folder's figures take their
// colours from its gex object; adata; nnz; n_batches; n_runs)
record Lowdim {
    id: String
    run: String
    method: String
    dataset: String
    unit: String
    modality: String
    dir: String
    key: String
    task: String
    coords: Path
    summary: Path
    params: Map<String, String>
    adata: Path
    nnz: Long
    n_batches: Integer
    n_runs: Integer
}

// The figures of one unit (dataset: the unit's id) on one method's coordinates (id <unit>.<method>), in plots/<method>/:
// per run and colour, and one comparison per colour; the unit's figures on the cells' coordinates (plots/spatial/) come
// with its first method's
record Plots {
    id: String
    dataset: String
    method: String
    dir: String
    plots: Set<Path>
}

// The scib-metrics scores of one run (those of the task that computed its embedding)
record Scores {
    id: String
    run: String
    dataset: String
    unit: String
    dir: String
    scores: Path
}

// The scib-metrics table and figure of one unit (dataset: the unit's id), a row per run of either modality
record ScoreTable {
    id: String
    dataset: String
    dir: String
    table: Path
    figure: Path
}

// The slim object of one unit (dataset: the unit's id; its obs, and every run's embedding, UMAP and t-SNE in obsm,
// X_<run>, X_umap_<run> and X_tsne_<run>; null for a shared folder, whose two objects with counts hold them), its
// listings, a CSV (table) and a JSON (listing) for each kind of entry: embeddings, kNN graphs (neighbors_), UMAPs
// (umap_) and t-SNEs (tsne_; each null when --lowdim leaves it out), and the cell names in its order (obs_names), which
// is the row order of every numpy and npz file of the folder
record Master {
    id: String
    dataset: String
    dir: String
    embeddings: Path?
    table: Path
    listing: Path
    neighbors_table: Path
    neighbors_listing: Path
    umap_table: Path?
    umap_listing: Path?
    tsne_table: Path?
    tsne_listing: Path?
    obs_names: Path
}

// One run's embedding (embedding_npy), kNN graph (connectivities_npz, distances_npz), UMAP and t-SNE (umap_npy,
// tsne_npy, each null when --lowdim leaves it out) as numpy and npz files, written from its dataset's slim object
record Arrays {
    id: String
    embedding_npy: Path
    connectivities_npz: Path
    distances_npz: Path
    umap_npy: Path?
    tsne_npy: Path?
}

// One object per dataset holding its counts and every run's embedding, UMAP and t-SNE (--assemble)
record Assembled {
    id: String
    dataset: String
    dir: String
    assembled: Path
}

// One row of datasets.csv: a dataset, its samples (;-separated), its folder, its cells, batches and labels (counted
// as in Dataset), and its counts object and summary. copy is the counts object to publish into the folder (the same
// file as adata, so the index names the copy): a shared dataset's is its counts with its runs' embeddings, UMAPs and
// t-SNEs
// (ASSEMBLE). It is null for a launch from the embeddings sheet, whose counts objects stay where the sheet points (the
// index names them there). The index leaves copy out.
record DatasetRow {
    id: String
    name: String
    modality: String
    samples: String
    dir: String
    n_obs: Integer
    n_batches: Integer
    n_labels: Integer
    adata: Path
    summary: Path
    copy: Path?
}

// One processed matrix, the matrix an embedding read (X only: float32 CSR, the cell names, var with the selection's
// statistics), once per task that wrote it: id <dataset>.<task name>, task its name within the dataset (hvg-01,
// the file's name in processed/), steps the steps that made it (log1pnorm>hvg)
record ProcessedRow {
    id: String
    dataset: String
    dir: String
    task: String
    steps: String
    h5ad: Path
}

// A trained model of a generative step (scvi-tools: scvi, scanvi, peakvi, multivi), once per task that trained it:
// id <dataset>.<task name>, task its name within the dataset (scvi-01, the folder's name in models/tasks/), step the
// step, model the folder scvi-tools saved (model.pt, without the data, and history.csv, the training curves). The
// runs of a task are those whose embeddings.csv row names it, or for scVI, whose scANVI task continued it.
record Model {
    id: String
    dataset: String
    dir: String
    task: String
    step: String
    model: Path
}

// The listing of one unit's processed matrices (processed/processed.csv; id: the unit's): name, steps, then the
// parameters of those steps, empty where a matrix's steps do not read one
record ProcessedListing {
    id: String
    dir: String
    table: Path
}

// One row of embeddings.csv: a run's embedding, as an obsm key (key, and umap_key and tsne_key, each null when
// --lowdim leaves it out) in its dataset's slim object (embeddings; in a shared folder, its dataset's object with
// counts) and as numpy and npz files, published with the row (embedding_npy, its kNN graph as connectivities_npz and
// distances_npz, umap_npy and tsne_npy, null likewise), where its dataset's counts object is published (adata, for
// nf-metacells, which reads the
// counts from there), and the run's parameters as key=value pairs joined by ';', sorted (params, which a launch from
// this sheet reads back)
record EmbeddingRow {
    id: String
    run: String
    dataset: String
    modality: String
    route: String
    dir: String
    key: String
    umap_key: String?
    tsne_key: String?
    embeddings: String
    embedding_npy: Path
    connectivities_npz: Path
    distances_npz: Path
    umap_npy: Path?
    tsne_npy: Path?
    adata: String
    params: String
}

