nextflow.enable.types = true

/*
 * Pipeline records, in the order the pipeline creates them (docs/architecture.md, "Records" has the id table). Each
 * record's fields are documented here, once; the workflows only say which record a channel holds. Modules declare
 * their own records inline.
 */

// One samplesheet row (assets/schema_input.json): a sample's input objects, the dataset they go into (empty: a
// dataset of its own, named after the id), its cell metadata CSV, and for a one-row dataset the obs column to cut it
// into one dataset per value
record Row {
    id: String
    dataset: String?
    rna: Path?
    atac: Path?
    metadata: Path?
    split_by: String?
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
// concatenated in that order.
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
}

// One modality of one sample, ingested once however many datasets it is in (converted, cells renamed, metadata
// attached, or the input as it is); id = <sample>.<modality>
record Assay {
    id: String
    adata: Path
}

// The cells one set of embeddings is computed on; id = <name>.<modality>, where a split part's name is
// <name>.<value>. n_batches counts the values of the --batch_key column (1 without it); nnz, the stored values of the
// largest matrix, sizes the memory of the steps that load it; summary is ANNDATA_INSPECT's.
record Dataset {
    id: String
    name: String
    modality: String
    samples: List<String>
    adata: Path
    n_obs: Integer
    n_batches: Integer
    nnz: Long
    summary: Path
}

// One run on one dataset; id = <dataset>.<run>. It carries what later steps need from its dataset (adata, nnz,
// n_batches) and how many runs the dataset has (n_runs): steps that gather a dataset's runs go on as soon as that
// many have arrived. steps, tasks and params come from its RunSpec.
record Run {
    id: String
    run: String
    dataset: String
    modality: String
    route: String
    steps: List<String>
    tasks: Map<String, String>
    params: Map<String, String>
    adata: Path
    nnz: Long
    n_batches: Integer
    n_runs: Integer
}

// The embedding a run produced, with its run's dataset fields. key is the obsm key inside the slim object
// (X_<step>), task the id of the task that computed it (<dataset>.<task name>, shared by runs that resolve to the
// same parameters).
record Embedding {
    id: String
    run: String
    dataset: String
    modality: String
    route: String
    task: String
    key: String
    embedding: Path
    summary: Path
    adata: Path
    nnz: Long
    n_batches: Integer
    n_runs: Integer
}

// A two-dimensional UMAP of one run's embedding, with what ASSEMBLE needs from the run (adata, n_runs)
record Umap {
    id: String
    run: String
    dataset: String
    umap: Path
    adata: Path
    n_runs: Integer
}

// The figures of one dataset: per run and colour, and one comparison per colour
record Plots {
    id: String
    dataset: String
    plots: Set<Path>
}

// The scib-metrics scores of one run (those of the task that computed its embedding)
record Scores {
    id: String
    run: String
    dataset: String
    scores: Path
}

// The scib-metrics table and figure of one dataset
record ScoreTable {
    id: String
    dataset: String
    table: Path
    figure: Path
}

// One object per dataset holding every run's embedding and UMAP
record Assembled {
    id: String
    dataset: String
    assembled: Path
}

// One row of datasets.csv: a dataset, its samples (;-separated) and its published counts object and summary
record DatasetRow {
    id: String
    name: String
    modality: String
    samples: String
    n_obs: Integer
    n_batches: Integer
    adata: Path
    summary: Path
}

// One row of embeddings.csv: a run's embedding and summary, and where its dataset's counts object is published
// (for nf-metacells, which reads the counts from there)
record EmbeddingRow {
    id: String
    run: String
    dataset: String
    modality: String
    route: String
    key: String
    embedding: Path
    summary: Path
    adata: String
}
