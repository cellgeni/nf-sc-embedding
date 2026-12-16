nextflow.enable.types = true

/*
 * Pipeline records, in the order the pipeline creates them (docs/architecture.md, "Records" has the id table).
 * Modules declare their own records inline; these are the shapes the workflows pass between them.
 */

// One samplesheet row: one input object per modality. `dataset` groups rows (it defaults to `id`).
record Sample {
    id: String
    dataset: String
    rna: Path?
    atac: Path?
    metadata: Path?
    split_by: String?
}

// One modality of one sample, ingested (converted, metadata attached); id = <sample>.<modality>.
// `produced` is true when ingest wrote the object, false for an input used as it is.
record Assay {
    id: String
    sample: String
    modality: String
    adata: Path
    produced: Boolean
}

// The cells one set of embeddings is computed on; id = <name>.<modality>. `produced` is true when the pipeline
// wrote the object (concatenated, split or converted), false when it is an input used as it is.
record Dataset {
    id: String
    name: String
    modality: String
    samples: List<String>
    adata: Path
    produced: Boolean
    n_obs: Integer
    n_batches: Integer
    nnz: Long
    summary: Path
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

// One route with one set of resolved parameters on one dataset; id = <dataset>.<run>.
// `tasks` maps each step of the route to the id of the task that computes it (shared by every run that resolves
// the step's parameters, and those of the steps before it, to the same values).
record Run {
    id: String
    run: String
    dataset: String
    modality: String
    route: String
    steps: List<String>
    tasks: Map<String, String>
    params: Map<String, String>
}

// How many runs a dataset has: steps that gather a dataset's runs start as soon as all of its own are done
record RunCount {
    dataset: String
    n_runs: Integer
}

// The embedding a run produced; key is the obsm key inside the slim object (X_<step>), task the id of the task that
// computed it (runs that resolve to the same parameters share it)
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
}

// A two-dimensional UMAP of one run's embedding
record Umap {
    id: String
    run: String
    dataset: String
    umap: Path
}

// The figures of one dataset: per run and colour, and one comparison per colour
record Plots {
    id: String
    dataset: String
    plots: Set<Path>
}

// scib-metrics of one run, and the table of every run of a dataset
record Scores {
    id: String
    run: String
    dataset: String
    scores: Path
}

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
