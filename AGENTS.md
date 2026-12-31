# nf-sc-embedding — maintainer notes

Nextflow pipeline that computes cell embeddings (PCA, LSI, spectral, the scvi-tools models; multiome WNN, MOFA+,
joint spectral and MultiVI; spatial ResolVI, scVIVA and BANKSY) of scRNA-seq, scATAC-seq and multiome AnnData, per sample or
pooled, with hyperparameter grids, batch integration (Harmony, residual regression), UMAP and t-SNE figures,
scib-metrics scores and an HTML report. It took
over the representation layer of cellgeni/nf-metacells. Design and contracts:
[docs/developers/architecture.md](docs/developers/architecture.md); the plan, release by release:
[docs/developers/roadmap.md](docs/developers/roadmap.md).

These notes are for everyone who works on the pipeline, people and coding agents alike (Claude Code reads this file
when the repository has no CLAUDE.md). Step-by-step procedures are Claude Code skills in the main checkout's
`.claude/skills/`, local and not in git (sessions in `.dev/` worktrees load them too): `req85978-check` (the
real-data run that ends each phase), `release`, `new-module`, `add-route`, `method-page` and `upstream-issue`.

## Environment (Sanger farm)

```bash
module load cellgen/nextflow/26.10.7 cellgen/nf-test
```

- **Nextflow:** `/software/cellgen/cellgeni/nextflow/26.10.7/nextflow` is the launcher, callable directly when
  `module load` fails (it does inside Claude's sandbox, where its Java module is missing).
- **GPU jobs:** LSF queue `gpu` (A100-80GB, H100-80GB, V100); driver 550 = CUDA 12.4. RAPIDS (rapids-singlecell
  ≥ 0.15) has no sm_70 kernels, so GPU requests ask for `gmem` ≥ 40000 MB, which only A100/H100 satisfy.
  - GPU work goes to `gpu`, `tiger22-inference` or `cub22-inference` only (the user's rule; never
    `gpu-basement`). The two forwarding queues send tasks to the tiger22/cub22 GPU clusters (NVIDIA L40S, 46 GB,
    sm_89) and need cost code `s4690`: `--gpu_queue cub22-inference --costcode s4690`.
  - The `gpu` queue's esub refuses an `sXXXX` group ("not an AI acceleration queue"), so it runs without a cost
    code: `examples/req85978.config` sets one, and only a config file can set it back to `null`
    (`.dev/req85978/gpu_queue.config`).
  - Which queue starts jobs changes by the hour: check `bqueues gpu tiger22-inference cub22-inference` first, and
    send a probe job (`nvidia-smi` with the pipeline's `-gpu` request) to a forwarding queue, whose state only shows
    once a job is forwarded. The `req85978-check` skill keeps what each queue did from 2026-12-08 to 2026-12-18.
  - `gpu`-queue host `farm-gpu0203` (A100, driver 550.163.01) failed SNAPATAC2_SPECTRAL in 3 of 5 runs of one input
    (twice CUDA_ERROR_ILLEGAL_ADDRESS, once no positive eigenvalue), where nine runs on other A100s, an H100 and the
    L40S never failed and its successful runs matched them; LSF shows no ECC errors. `.dev/req85978/gpu_queue.config`
    keeps GPU tasks off it with `-R "select[hname!='farm-gpu0203']"`, which LSF merges with the executor's memory
    `-R`. A race in the port is not ruled out: the farm's newest compute-sanitizer (module `cuda-12.1.1`) cannot
    attach to the image's CUDA 12.9 runtime (`.dev/p13/spectral_fail`).
- **GitHub CLI:** `/software/cellgen/cellgeni/github-cli/2.93.0/bin/gh` (not on PATH); run it outside Claude's
  sandbox. Inside it, `curl` reaches docs.seqera.io, pypi.org and the scanpy docs, but not code.claude.com.
- **Scratch work** (spikes, test runs, image pulls) goes in `.dev/`: git-ignored, and on lustre, so compute nodes
  see it. Claude's sandbox cannot run commands in a git worktree under `.dev/` (bwrap: "Can't mkdir parents …
  Read-only file system"), so commands there run outside it.
- **Group quota:** lustre counts a file against its group. The folders here are setgid `cellgeni`, but a tool that
  sets a file's group itself writes the primary group, `team278`, which has 1 MB on scratch124: a gem install failed
  with "Disk quota exceeded". Run such tools under `sg cellgeni`, or on the node's `$TMPDIR`.
- **The login node is CPU-throttled:** run anything heavier than a unit test on a compute node or through LSF
  (`-profile sanger`).
- **node-13 hosts (AMD EPYC7713, 22 of them) ran PBMC10K's `seurat_v3` PCA at one CPU** in 40–129 s, on either
  input, where an Intel host took 10–12 s (2026-12-18, `.dev/p13/pca_timing`). Step runtimes from them are not
  comparable: the docs run's slow tasks were rerun with `-R "select[model!=EPYC7713]"`
  (`.dev/pbmc10k/avoid_node13.config`). On 2026-12-19 a SCANPY_REGRESSOUT task hung on node-13-13 for 25 min
  before its first log line, where the same command took 21 s on another host (`.dev/p17/regress_debug`); the PBMC
  pair run keeps every CPU scanpy task off them (`.dev/pbmc_pair/avoid_node13.config`). A task stopped with `bkill -s
  TERM` exits 143, which `conf/base.config` does not retry, so the run stops: resume it.
- **Images too large for the login node's `/tmp`** (the scib-metrics image) fail to pull there with "no space left
  on device". Pull them on a compute node with `SINGULARITY_TMPDIR=$TMPDIR` and copy them into
  `/nfs/cellgeni/singularity/images/` under `sg cellgeni` (`.dev/pull_scib.sh` did this).

## Commands

- **Lint:** `nextflow lint -o concise .` must report 0 errors. Locally, also exclude `.dev` and `.claude` (other
  sessions' worktrees); `-exclude` replaces the defaults, so give them all: `-exclude .git -exclude .lineage -exclude
  .nextflow -exclude .nf-test -exclude nf-test.config -exclude work -exclude nf-work -exclude .dev -exclude
  .nf-test-shards -exclude .claude`. Expected warnings: `collectFile` and `toList` (twice: the samplesheet and the
  embeddings sheet) with static typing in `main.nf`, `collectFile` in ASSEMBLE (the processed listings), the
  right-wins join in ingest, and nine `projectDir` uses in `docker/wave/main.nf`.
- **Module specs:** `nextflow module validate modules/cellgeni/<tool>/<step>`. Publishing to the registry
  (`nextflow module publish <dir>`) needs `NXF_REGISTRY_TOKEN`; `-dry-run` validates without uploading.
- **Tests on the farm:** `tests/scripts/run_tests.sh` (from the repository root) submits LSF jobs, each a `.bsub` in
  `tests/scripts/` that also runs alone: the data fetch, the CPU nf-tests (every module's `main.nf.test`, tag
  `modules`, and `tests/main.nf.test`, tag `pipeline`, one test per test profile) in 6 shards, the GPU job
  (`gpu.nf.test` files, tag `gpu`, and `tests/python -k gpu`; `GPU_QUEUE`, default `cub22-inference` with `COSTCODE`
  s4690) and the Python tests in the scanpy, snapatac2 and scib-metrics images. `UPDATE=1` updates snapshots and merges
  the entries each job wrote back (`merge_snapshots.py`). Logs, JUnit reports and `summary.txt` go to `tests/logs/<date-time>/`. One module:
  `bsub -J <name> -env "all, N=1, TESTS=modules/cellgeni/<tool>/<step>/tests/main.nf.test" < tests/scripts/run_tests.bsub`
  (`-J` replaces the file's `nft-cpu[1-6]`, which would start six jobs in one copy; `TESTS` takes several files
  separated by spaces, not a folder, which would add its `gpu.nf.test`). Jobs
  copy the repository into `.nf-test-shards/cpu-<index>`, so two jobs at once need `COPY=<name>` each.
  GitHub runs only lint and the Python tests in the scanpy and snapatac2 images. A job that fails at checkout
  ("Failed to connect to github.com port 443") hit a GitHub network error: `gh run rerun <id> --failed`.
- **Output checks:** `python3 tests/scripts/check_outputs.py <outdir>` (standard library only) checks the output
  contract; the pipeline tests run it on every profile, and it checks REQ-85978's and PBMC10K's results.
- **Pipeline:** `nextflow run . -profile test,sanger` (also `test_atac`, `test_paired`, `test_10x`, `test_split`,
  `test_grid`, `test_scib`, `test_embeddings`, `test_steps`, `test_multiome`, `test_integrate`, `test_models`,
  `test_spatial`; add `-stub-run` for a wiring check,
  still with `sanger`: the modules' `eval()` version outputs run in stubs too, so stubs need the containers). Test
  samplesheets use paths relative to the repository root, so run from there.
- **Test data:** synthetic only; never commit or upload real data. The data files are in iRODS
  (`/archive/cellgeni/tests/nf-sc-embedding/v1/`, listed with MD5s in `tests/data/irods.csv`) and git-ignored; the
  sheets are in git. `nextflow run tests/fetch_data.nf` downloads them (cellgeni/irods/getfile, installed from the
  registry); `tests/data/make_test_data.py` writes them anywhere (its header has the `uv run` command). A version is
  never changed: `tests/scripts/upload_test_data.sh v2` uploads a new one, as `cellgeni-su`, the only account that
  may write under `/archive/cellgeni` (ab76's iRODS home has no quota either). v1 lacks the spatial and Velocyto
  files (`spatial*.h5ad`, `velocyto*.h5ad`): the farm test jobs make them with `make_test_data.py`.
- **Docs site:** `docs/` is a Jekyll site (Just the Docs as a remote theme) that GitHub Pages builds from `dev`
  `/docs` (a branch build: `main` from 0.1.0, `dev` since 2026-12-19), so the site shows a change as soon as it merges
  into `dev`, before a release. Parents in the nav are matched by title, so titles are unique. `.dev/jekyll/build.sh`
  builds it with the github-pages gem in a Ruby container on a compute node, and `.dev/jekyll/check_site.py <site>
  docs` checks pages, links, anchors and formulas. The method pages' PBMC10K figures and numbers come from
  `docs/_scripts/pbmc10k/run.sh` (`_data/pbmc10k.json`, `assets/pbmc10k/`); the batch-correction pages' from
  `docs/_scripts/pbmc_pair/run.sh`, PBMC10K pooled with 10x's sorted PBMC 10k and labelled by CellTypist
  (`_data/pbmc_pair.json`, `assets/pbmc_pair/`).

## Design rules

Agreed at the end of the 2026 pipeline review; new code follows them, and code that breaks one is a bug.

- **Routes are principles, not tools.** A route chains method-level steps (feature selection, TF-IDF + SVD, spectral
  embedding, PCA), so the tool behind a step can change without renaming the route or the step. Routes that share a
  step share its task.
- **Records carry what later steps need.** A step never joins pipeline information back in when the record could
  have carried it. A join only puts a module's output back on its input record.
- **The data path uses channel operators.** Anything derived from the samplesheet is computed with operators
  (`groupBy`, `join`, `flatMap`, `filter`), not as a Groovy value before the run. Groovy functions are for planning
  from the runs sheet, cross-row validation, and small pure helpers.
- **`main.nf` is includable:** nf-metacells and other pipelines build on it. Its `params` block is the input and its
  `output` block the output, and every output has a named record type. Help, `validateParameters()` and the params
  summary run only at launch (`moduleDir == projectDir`).
- **One alias per case, with fixed arguments.** No helper inspects an input to build a tool's arguments.
- **A process declares only what it uses** (agreed 2026-12-18, after Ben Sherman's answer on nextflow#8190; the
  modules follow it from 0.1.1). No `meta`: what config reads (`nnz` for memory, `engine` for a module that runs on
  both engines) is a declared input, and everything else goes around the process and is joined back by `id`.
- **One module per engine** (from 0.1.1). GPU code has modules of its own, named by tool (`rapidssinglecell/pca`,
  `cupy/lsi`), so the registry shows plainly which tool and image a module needs. A module whose tool runs on both
  engines in one image takes an explicit `engine` input (`scibmetrics/benchmark`).
- **Helpers are Nextflow functions, not `lib/` classes.** Only the launched project's `lib/` is on the classpath, so
  a pipeline that includes `main.nf` would not find ours; Nextflow's strict-syntax guide keeps helper functions in
  scripts and leaves `lib/` to custom types and Groovy waiting to be ported (checked 2026-12-18).
- **Existing tools first:** adata-cli or the method's own library before a custom script. When a tool lacks a
  feature, keep the script, ask upstream, and switch once the feature ships.
- **No silent mismatches.** The samplesheet and the runs sheet must agree; the pipeline fails early and says why.
- **One way to say each thing.** No parameter repeats what a samplesheet column or the runs sheet expresses, and no
  flag is carried around for one decision. Samplesheet columns say how files become datasets; params name obs
  columns that mean the same thing in every dataset.
- **Visible choices are agreed first.** Defaults, figure style and output names are proposed to the user and agreed,
  never settled inside a module. Seeds default to 4.
- **Compute once.** A shared task (a selection step, a UMAP, a score) runs once and fans out to its runs.
- **Comments:**
  - no column-header lines;
  - a `take` is commented inline;
  - a record's fields are documented once, in `workflows/types.nf`;
  - a channel comment gives its type, its count on the running example and one example id.
- **Ids:** sample, dataset and run names never contain `.`; the pipeline joins an id's parts with `.` (a split
  dataset is `<dataset>.<value>`), so ids never collide and split unambiguously. RNA features are named by gene id.

## Conventions

- **Strict syntax and static types** (`nextflow.enable.types = true`) in every script.
- **Modules** (46 in `modules/cellgeni/`, 43 of them published to the registry at 0.1.0 with release 0.5.0 and `bivi`
  at 0.1.1 on 2026-12-31, and `cellgeni/irods/getfile` from the registry) take one record and emit one, with no
  `meta` (the design rules):
  - an input record declares only what the script or config reads: `nnz: Long?` where `conf/modules.config` sizes
    memory by it, `engine: String?` for a tool that runs on both engines in one image (`scibmetrics/benchmark`, the
    six `scvitools/*` models, `bivi`);
  - everything else goes around the process and is joined back by `id` after the call: an input is part of the task
    hash, so anything carried through reruns the task on `-resume` when it changes
    ([docs/developers/architecture.md](docs/developers/architecture.md), "Records");
  - `<tool>_<step>_args: String?` and `output_prefix: String?` fields, resolved in an `ext [prefix:, args:]` block
    placed before `input:` (after it, the linter reads it as a stage directive);
  - `ext.args` is left to users and replaces the record's arguments.
- **The workflow builds every tool's arguments** from the run's resolved parameters (`workflows/routes.nf`);
  `conf/modules.config` holds only resources.
- **Outputs:** every dataset has a folder, `dir` (relative to `--outdir`): the dataset's name (`/<value>` for a split
  part), with the samples under `samples/` when any row names a dataset, then `/gex` or `/atac` for a multiome
  dataset's runs on each modality's own cells (`--multiome_mode independent` or `all`). A multiome dataset's shared
  cells (`shared`, the default, or `all`) are two datasets, `<name>.shared.gex` and `<name>.shared.atac`, cut by
  SHARED (ANNDATA_INTERSECT) to the cell names both objects have, in the gex object's order, and published in the
  dataset's folder (`shared`). `membersOf` works out `dir` and `shared` and every record after it carries them, so
  the output block only reads `dir`. Each folder holds the counts object, the slim object of every embedding,
  UMAP and t-SNE (none in a shared folder: ANNDATA_ASSEMBLE_SHARED gives each of its datasets its counts object with
  its runs' obsm entries, published as `DatasetRow.copy`), each run's embedding, UMAP and t-SNE as numpy files and its
  kNN graph as two npz files (`embeddings/runs/<run>.npy`, `lowdim/umap/<run>.npy`, `lowdim/tsne/<run>.npy`,
  `neighbors/connectivities/<run>.npz` and `neighbors/distances/<run>.npz`, rows in the order of the folder's
  `obs_names.txt`; `--lowdim` says which of UMAP and t-SNE), and a listing per folder (`embeddings.csv`,
  `neighbors.csv`, `lowdim/umap.csv`, `lowdim/tsne.csv`, with JSON), whose rows carry each run's route or embedding,
  task and parameters (ANNDATA_ASSEMBLE's `fields` and `groups`), and `processed/`: the matrix each embedding read
  (`Embedding.processed`, written by the task `processed_task`), once per task, as `processed/tasks/<task>.h5ad`
  with a `processed.csv` listing (`ProcessedRow`, `ProcessedListing`; none for a run that read the counts object).
  Only the listings sit at the top of `embeddings/`, `neighbors/`, `lowdim/` and `processed/`: the files go in
  subfolders named by what they hold (the user's choice, phase 14). `plots/` has a folder per method (`umap/`,
  `tsne/`, each with `<colour>[.<page>].png` and `<colour>/<run>.png`) and `spatial/`. `index/`
  holds the index files (the output block's `index` directive). `software_versions.yml` and `runs.csv` (what each
  run name stands for, shared by every dataset: `runRows`, or `importedRunRows` from embeddings) are at the top. No
  run reports.
- **Two inputs:** `--input` with `--runs`, or `--embeddings` (a sheet in `index/embeddings.csv`'s format). From
  embeddings, FROM_EMBEDDINGS makes the `Dataset` and `Embedding` records DATASETS and EMBED_* make in a full run
  (each dataset's rows become one slim object, `X_<run>`), `specs` holds only the scib baselines
  (`baselineSpecs`), and the counts objects are not copied (`DatasetRow.copy` is null), except a shared folder's,
  which ANNDATA_ASSEMBLE_SHARED writes again with the sheet's embeddings. A run's parameters travel
  as `index/embeddings.csv`'s `params` column (`paramsText`: `key=value` pairs joined by `;`), which the sheet reads
  back (`paramsOf`) into `Embedding.params`, so a launch from embeddings lists them as a full run does.
- **Records:** pipeline record types live in `workflows/types.nf` and stay few and readable. Every channel item has
  a unique `id`: dataset `<name>.<modality>` (shared cells `<name>.shared.<modality>`), run `<dataset>.<run>`, task
  `<dataset>.<step>[-NN]`. A folder is a *unit* (`unit`: the dataset's id, or `<name>.shared` for the two datasets of
  shared cells); ASSEMBLE, VISUALISE and EVALUATE gather by it, and `n_runs` counts the unit's runs. Run names are
  unique across modalities, so a shared folder's files never collide.
- **Data between steps is standard AnnData:**
  - a prepared `.h5ad`;
  - slim objects: cell names plus one obsm entry, and no count matrix;
  - a JSON summary per step, which nf-tests snapshot.

  Steps align by cell name, never by position.
- **Runs:** a route names its embedding step (`routeEmbedding()`). Each run chains a selection and a
  normalisation before it, which the runs sheet's `normalize`, `select` and `select_on` choose (`modalitySteps()`,
  defaults in `routeDefaults()`), a residual regression (`regress`, gex) and a batch integration after it
  (`integrate`), all chain keys (`chainKeys()`), which `runSteps()` orders: [select on counts] [normalize] [select
  on normalized] [regress] embedding [integrate]. The embed workflows end at the embedding; INTEGRATE runs Harmony
  on the embeddings of the runs that integrate, and an `Embedding` carries its steps' task names (`tasks`). Each step declares the parameters it reads (`stepParams()`). A task's signature is its step's
  parameters plus the steps before it, in order, with theirs; its name is the step, with `-NN` (order of first
  appearance) when the runs give several signatures, so runs that agree on a step and the steps before it share the
  task. The embed workflows run one stage per step kind, each through its own alias when a module serves two
  places (SCANPY_HVG_BEFORE/AFTER, SNAPATAC2_SELECTFEATURES_BEFORE/AFTER); a task reads the product of the step
  before it (joined by that task's id), or the counts object when it is its run's first step. Adding a route
  touches (the `add-route` skill has the whole checklist, with tests and docs):
  - `routeEmbedding`, `routeDefaults`, `stepParams`, and the `defaults` map in `main.nf`;
  - an `*Args` builder;
  - a branch in `embed_<modality>`;
  - the params block, `nextflow_schema.json` and `assets/schema_runs.json`;
  - the diagram on the README and the docs home: `LANES` in `docs/_scripts/diagram/pipeline.py`, which redraws
    `docs/assets/pipeline.svg`.

  A new normalisation or selection is a value in `modalitySteps` and a stage in its modality's embed workflow.

  The generative models (`gex:scvi`, `gex:scanvi`, `atac:peakvi`, `multiome:multivi`; `countSteps()`) read the
  counts in the features of the step before them (`Embedding.processed` or `selected`), and `checkPoints` refuses a
  normalisation they would not read (one not followed by a selection on its values). `gex:scanvi` puts an `scvi`
  step before its embedding (`routeModels()`), so it continues the model a `gex:scvi` run of the same `scvi_*`
  values trains. Each emits its model as a `Model` record (the embed workflows' second emit), published in
  `<dir>/models/tasks/<task>/` and listed in `index/models.csv`.

  The spatial routes (`gex:resolvi`, `gex:scviva`, `gex:banksy`; `spatialSteps()`) also read the coordinates,
  `obsm[--spatial_key]`, and find neighbours within each `--slice_key` section; they select no gene by default.
  ANNDATA_INSPECT counts the coordinates' columns (`Dataset.n_spatial_dims`; its stub says 2), and `main.nf`
  (`located`, a `map`) stops the launch on a dataset a spatial run applies to that has none. `gex:scviva` puts an
  `scvi` step before its embedding, as `gex:scanvi` does, and reads that step's embedding as the neighbours'
  expression. `spatial_key` and `slice_key` are in `stepParams` (task signatures) but not in the runs schema.

  A multiome route (`multiome:wnn`, `multiome:mofa`, `multiome:spectral`, `multiome:multivi`) has one step and no
  chain keys. Its entry
  names a gex run and an atac run of the sheet (`gex_run`, `atac_run`: `jointInputs()`, checked in `checkPoints`),
  and its `Run` is a run of the shared folder's gex dataset with modality `multiome`. EMBED_MULTIOME joins each run
  to its two inputs' `Embedding` records (after INTEGRATE) by `<unit>.<modality>.<run>`. WNN's `Embedding.graph`
  replaces NEIGHBORS' graph; MOFA+ reads `processed ?: counts` through `selected`, the joint spectral and MultiVI
  the counts through the processed matrix's features.

  Every runs-schema property carries nf-schema's `meta`, so entries come back as maps.
- **GPU:** one module per engine. GPU code has modules of its own, named by tool (`rapidssinglecell/pca`,
  `rapidssinglecell/regressout`, `rapidssinglecell/harmony`, `rapidssinglecell/neighbors`, `rapidssinglecell/umap`,
  `cuml/tsne`, `cupy/lsi`, `cupy/spectral`), each with a self-contained
  script, the RAPIDS image, label `process_gpu` and `accelerator 1`; the CPU module of the same step (`scanpy/pca`,
  `atac/lsi`, …) has no GPU path. `scibmetrics/benchmark`, the `scvitools/*` modules and `bivi` (PyTorch in one image)
  set `accelerator` from their `engine` input, and `conf/sanger.config` asks 10000 MB of GPU memory for the latter
  (their PyTorch has V100 kernels; scVI used 1–2 GB in tic-4101). The workflow
  resolves each task's engine (`resolveEngine`), sends the task to the CPU or the GPU module (`filter` on the engine,
  then `mix`), and joins the output back by `id`. `conf/base.config` gives tasks with an accelerator `--nv`, and
  `conf/sanger.config` adds the LSF `-gpu` request and the `gpu` queue.
- **Containers:**
  - CPU images and the scib-metrics image are Seqera Containers (Wave) builds of `docker/<image>/environment.yml`
    (pip packages), pinned by tag. Wave builds pip packages only for a signed-in user (`TOWER_ACCESS_TOKEN`) since
    December 2026, so the harmonypy, muon, scvi-tools, pybanksy and openTSNE images are conda only (scvi-tools' Wave build reported exit
    137 in its cache export, after the push: check the registry before rebuilding);
  - the CUDA RAPIDS image is `quay.io/cellgeni/rapids-singlecell:0.18.1`;
  - never `latest`, and no `docker://` prefix.
- **Scripts:** module scripts live in `resources/usr/bin/` and are self-contained: no shared helper copied between
  modules. Each exports `PYTHONNOUSERSITE=1` and puts `NUMBA_CACHE_DIR` and `MPLCONFIGDIR` under
  `${TMPDIR:-/tmp}/nxf-$(id -u)`, a folder per user: LSF jobs have no `TMPDIR` or pass the head job's (`/tmp`), and a
  shared `/tmp/numba` or `/tmp/matplotlib` belongs to whoever made it first.
- **Memory:** steps that load a count matrix ask for 8 GB plus bytes per stored value (their `nnz` input, counted
  by ANNDATA_INSPECT) in `conf/modules.config`; a GPU module shares its CPU counterpart's pattern and factor. When a
  step's memory use changes, re-measure the factors with `.dev/memory/calibrate.py` (peak RSS per stored value, from
  the traces of a real run: `-with-trace`, which `.dev/req85978/run_phase.sh` passes; reports are off by default).
  `withName` patterns end in `.*` so they match a module's aliases.
- **Versions** go to `topic:` records; `eval("python3 -c ...importlib.metadata...")` picks the distribution inside
  one call.
- **Params** are flat, typed in `main.nf` `params {}`, and documented in `nextflow_schema.json`. Params that only
  config uses (`outdir`, `publish_mode`, the Sanger GPU settings) live in `nextflow.config`.

## Known gotchas

- **The static type checker accepts only Nextflow's standard library.** Not available:
  - `toString()` on String, Integer or Path (use `"${x}"`);
  - `matches` (use `==~`), `padLeft`, `Map.findAll`, `combinations`, `Path.toFile`;
  - dynamic `params[name]`.

  Use `entrySet()`, `subMap`, `collect`/`collectMany`/`inject`, and `toList()` before `+` on lists. Also missing:
  `String.split` (`tokenize` drops empty fields: `line.replace(',', ' ,').tokenize(',')` keeps them, padded),
  `List.drop`, `Path.toAbsolutePath` (use `file(p.toUriString())`).
- **More type-checker limits** (phase 12, in `workflows/routes.nf`):
  - `toUnique()` on a list of maps or records fails at run time ("LinkedHashMap cannot be cast to class
    java.lang.Comparable"): dedupe by a string key's first index, `keys.indexOf(keys[i]) == i`.
  - `collectMany` returns an Iterable: call `.toList()` before indexing it or adding to it.
  - `in` on an `Iterable<K>` (a map's `keySet()`) does not type-check: collect to strings and use `.contains`.
  - A conditional whose branches give `List` and `List<?>` fails: build the values as GStrings, or use an explicit
    `if`.
- **A typed workflow with one `emit`** returns that channel itself when called (no `.name`); with several, a record
  of them.
- **Gathering per dataset:** with static types, `groupTuple` is discouraged and `collect()` waits for the whole run.
  Map items to `tuple(dataset, n, item)` and call `groupBy()`, which emits `[dataset, Bag]` as soon as n items
  arrive. `Run`, `Embedding`, `Neighbors` and `Umap` records carry n as `n_runs` (set where `main.nf` makes the
  runs), and gather by `unit`.
  - `groupBy()` ignores `groupKey(dataset, n)`: given `tuple(key, item)` it has no size and emits every group only
    when the channel ends. That made REQ-85978's figures and scib tables wait 2 h for one slow task in another
    dataset. `.dev/slow_stub.sh` (one task sleeps) shows the difference in a stub run.
  - A group that gets more than n items fails the run, and so does one that ends with fewer.
- **`join(by:)` works many-to-one on records**, which is how shared tasks fan out to their runs. It streams: each
  record is emitted as soon as its match on the other side has arrived. Its "Join fields … overwritten" warning is the
  intended right-wins update.
- **`collect()` returns a Bag, which does not keep the channel's order;** `toList()` does (lint discourages it).
  `main.nf` gathers the samplesheet rows with `toList()`: a pooled dataset is concatenated in samplesheet order.
- **A `Value` has no `collectFile` or `filter`:** `collect()` and `toList()` return a Value, and
  `flatMap { x -> [x] }` turns it back into a channel (how `main.nf` writes `software_versions.yml`, and drops the
  empty list `toList()` gives for the sheet a launch does not use). The type checker knows Nextflow's version as
  `nextflow.version`, not `workflow.nextflow.version`.
- **The output block's `path` closure takes only `>>` statements** (no `if`), but a `null` source is skipped, which
  turns publishing off per record (`umap_npy` or `tsne_npy` when `--lowdim` leaves the method out, `DatasetRow.copy`
  from embeddings). An index column
  holding a file the same record publishes shows the published path; `index { header([...]) }` picks the columns.
- **Sheets as typed params:** a nullable `Channel<R>?` param works (`--input`, `--embeddings`). Reading a sheet into
  records ignores extra columns and gives `null` for an empty or missing cell, and the cast does not validate: only
  the param's `"schema"` key in `nextflow_schema.json` makes `validateParameters()` check the rows (124f139 dropped it
  for the samplesheet, and ids with a `.` passed until phase 9).
- **`-resume <session>` works only from the checkout that ran the session:** its cache is `.nextflow/cache/<session>/`
  in that launch folder, and a task's hash includes the absolute path of its module's `resources/usr/bin` (it is on
  the task's `PATH`). Resumed from another worktree, even with the cache copied, every module with scripts reruns
  (REQ-85978 started over from ADATA_ATTACHOBS). Run a phase's REQ-85978 resume from the worktree that ran the last
  one, with the new branch checked out there.
- **`-with-trace` skips an existing file:** the run keeps the old trace, writes none, and only warns in
  `.nextflow.log` (unless `trace.overwrite`). Give each launch its own trace name.
- **A shared folder's two objects must have the same cells in the same order:** the folder has one
  `obs_names.txt` for the numpy files of both modalities, and SCIBMETRICS_COLLECT checks that every row of a table
  scored the same cells (a hash of the ordered names of the labelled cells). adata-cli 0.18.1's `subset --obs` keeps
  the source order, not the names file's, so ANNDATA_INTERSECT cuts with anndata (a backed read indexed by the shared
  names; a draft upstream request is in `.dev/p13/adata-subset-order/`). Each object keeps its own obs, so labels
  that differ between a sample's gex and atac objects fail COLLECT: the samplesheet's `metadata` column serves both.
- **`error()` inside a `flatMap` closure** is reported only as "Unexpected error [UndeclaredThrowableException]";
  inside `map` its message shows. Checks that stop the run go in a `map`.
- **A function parameter typed as a record casts its argument:** a samplesheet row read from a file without some
  columns is not a complete `Row` and fails the cast. Pass a `List<Row>` instead: lists are not cast element by
  element.
- **When `main.nf` is included, `projectDir` is the including pipeline's folder** and `params` are its params.
  Pipeline files are found from `moduleDir`, and helpers in `workflows/` never read `params`: `main.nf` passes the
  values in (the step `defaults`). `.dev/p4checks/compose/` includes `main.nf` from another script.
- **Never edit a script while something runs it:** bash reads a script as it goes, so an edit, a commit or a branch
  switch in its checkout while a job or a person runs it ends in a syntax error at a random line (the iRODS upload in
  phase 15). Wait until it has finished.
- **Module scripts are part of the task hash:** editing a `resources/usr/bin` script reruns its module's tasks, and
  everything downstream, on `-resume`.
- **nf-test 0.9.5** (the farm runner's notes, phase 15):
  - it runs Nextflow with `-c nextflow.config -c tests/nextflow.config`, so `conf/base.config` applies in module
    tests: a GPU module's task (or scib's with `engine: 'gpu'`) gets `--nv`;
  - it has no option to leave out a tag: the GPU tests live in `gpu.nf.test` files tagged `gpu` and not `modules`;
  - on exit it deletes the scripts of every test it parsed, including those another shard is about to run, finds no
    tests under a linked folder, and stops on Claude's `.claude` placeholders: each job runs in its own copy
    (`tests/scripts/copy_repo.sh`, `.nf-test-shards/`);
  - `tests/lib/*.groovy` classes (its default `libDir`) are available in `then` blocks (`Outputs.files`, `rows`,
    `check`);
  - it launches Nextflow in the test's own folder (`.nf-test/tests/<hash>`), where the sheets' relative paths fail
    ("Input file 'tests/data/samplesheet_gex.csv' does not exist"). Its `stage { symlink ... }` block parses but
    nothing calls the staging code, so each pipeline test links `tests/data` there itself (`Inputs.link`);
  - `profile` is allowed only for a whole file, not in a `test()` (MissingMethodException): each pipeline test loads
    its profile's file with `config "../conf/test_x.config"`;
  - a shard's copy of a snapshot file holds every entry the file had when the job started: copying the whole file
    back lost the entries other shards wrote (the ten pipeline tests share `tests/main.nf.test.snap`), so
    `tests/scripts/merge_snapshots.py` copies back only the entries written since the job's start.
- **LSF jobs submitted from a non-login shell have no `module` command** (Claude's shell): the `.bsub` files source
  `/usr/share/modules/init/bash` and add `/software/modules` to `MODULEPATH` when it is missing.
- **Outside Claude's sandbox `$TMPDIR` is `/tmp`,** shared with every user (another user's `/tmp/files.txt` was read
  by mistake in phase 15): temporary files go in the session scratchpad or `.dev/`.
- **The output block publishes an absolute `path` outside `outputDir`:** `tests/fetch_data.nf` writes into
  `${projectDir}/data/` whatever `--outdir` says. Launched from the repository root, a script in `tests/` also loads
  the root `nextflow.config` (the launch folder's), hence its "no process matching config selector" warnings.
- **The rapids-singlecell image has no pip:** `tests/scripts/pytest_in.sh` installs pytest once with the scanpy
  image's pip (Python 3.12), for all of them. pytest is pure Python, so the same copy serves the scanpy 1.13.1 image's
  Python 3.13.
- **iRODS:** only `cellgeni-su` may write under `/archive/cellgeni` (`cellgeni#archive` reads). Run as that account
  in ab76's checkout, git refuses the repository ("dubious ownership": `git -c safe.directory='*'`), `mktemp` makes
  0600 files (chmod them before others read them), and `mv` asks before replacing a file the account cannot write
  (`mv -f`); getfile 0.0.1 passes
  strict lint, but its `meta.yml` fails `nextflow module validate` (inputs without `type`/`description`, `output` an
  object), so CI validates only modules without a `.module-info`.
- **adata-cli `concat --label X` refuses a column X that an input already has.** ADATA_CONCAT adds the label only
  when no input has it, keeps theirs when every input has it, and fails on a mix.
- **nf-test process blocks are GStrings:** escape run-time interpolation (`"\${p.id}"`) in chained tests.
- **A `List<Path>` input renders as `[a, b]` in a script** (Groovy's list text): write `${files.join(' ')}`. A stub
  does not show it, since stubs do not pass the list to the script (ANNDATA_KNNAGREEMENT and REPORT_HTML failed on
  their first real run).
- **scib-metrics computes a PCA of X when given no pre-integrated embedding,** and a slim object has no X
  (`n_components -1`): with no baseline (one batch), SCIBMETRICS_BENCHMARK passes the run's own embedding, which only
  pcr_comparison would read, and that is off then.
- **A process that publishes to a topic** cannot also consume `channel.topic('versions')`'s gathering downstream:
  REPORT_HTML, which waits for everything, has no versions topic, or the run would wait for itself.
- **samplesheetToList** returns rows in the schema's property order, with empty cells as `[]`. Properties marked
  `meta` come back as one map, the row's first element (`[[route: 'gex:pca', name: [], ...]]`), still with `[]` for
  missing keys. A runs-sheet list value stays a List.
- **snapATAC2's Rust backend takes CSR only;** scripts convert before calling it.
- **snapATAC2 has two IDF formulas:** its cosine spectral (Rust) weights features by log(n / df), its Python `idf()`
  (jaccard, Nystrom) by log(n / (1 + df)). The GPU port first used the second: eigenvalues off by about 1e-4. Since
  phase 12 SNAPATAC2_SPECTRAL passes `feature_weights` of one and CUPY_SPECTRAL (the port) has no IDF line: the
  weighting is the normalisation step's, and an IDF-weighted input gives snapATAC2's own embedding. Its
  `multi_spectral` (2.10) takes no feature weights and applies log(n / df) itself, so SNAPATAC2_MULTISPECTRAL reads
  counts: a TF-IDF input would be weighted twice.
- **snapATAC2 2.10's `select_features` orders tied totals by CPU:** it ranks with `np.argsort`'s default sort, which
  orders equal values differently on AMD EPYC7713 and Intel hosts (same NumPy 2.5.5; `NPY_DISABLE_CPU_FEATURES` does
  not change it), so peaks tied at a cut swapped between REQ-85978 runs (7 of 45,382 and 26 of 100,000).
  SNAPATAC2_SELECTFEATURES replaces its private `_find_most_accessible_features` with a stable copy
  (`most_accessible`) and stops if that function is gone: drop the copy once scverse/SnapATAC2#531 is fixed.
- **muon's WNN** (0.2.2) keeps each cell as its own neighbour, like rapids-singlecell, and leaves Seurat's per-cell
  L2 scaling of the embeddings to the caller (`mu.pp.l2norm`): MUON_WNN scales them and drops the diagonal.
- **cuSPARSE uses int32 indices:** CUPY_LSI and CUPY_SPECTRAL refuse matrices with 2^31 or more non-zeros.
- **cuSPARSE SpGEMM runs out at scale:** even a product with a diagonal matrix failed with
  `CUSPARSE_STATUS_INSUFFICIENT_RESOURCES` at 1.35e9 non-zeros. Scale a CSR matrix's stored values in place instead
  (the row scaling kernel of `cupy_spectral.py`; `atac_tfidf.py` scales in place with NumPy, on CPU only: its GPU
  kernel went with the TF-IDF's move out of `atac_lsi.py`).
- **rapids-singlecell 0.18.1's HVG cut-off lets genes without counts through:** their normalised dispersion is NaN,
  which it maps to 0, so they pass whenever the cut-off is ≤ 0 (scanpy 1.12 maps NaN to −inf). The pipeline has had
  no GPU HVG since phase 12, but its sparse PCA also refuses them ("There are genes with zero expression"):
  `rapidssinglecell_pca.py` masks them out.
- **scanpy's `cell_ranger` HVG flavour bins genes by percentiles of their mean** and fails ("Bin edges must be
  unique") when more than 10% of them have no counts, as in most raw 10x matrices (PBMC10K: 7,079 of 36,601). Below
  that, those genes skew its lowest bin: on REQ-85978's pooled object (7.5%) they changed 921 of 2,000 selected genes.
  SCANPY_HVG leaves genes without counts out before selecting, as `recipe_zheng17` does; that changed at most 4
  genes of 2,000–5,000 for `seurat` and `seurat_v3`.
- **Cells similar to no other cell** (most have no counts in the selected peaks) are embedded at the origin by both
  engines. snapATAC2 alone gives each cell without counts an eigenvalue-1 component of its own (6 of the 27 kept on
  REQ-85978's pooled object), mixed with the trivial one, and fails (ARPACK error -9999) on a cell whose peaks no
  other cell has or that stores only zeros. Those 6 components held 92% of the embedding's variance and none of its
  batch signal, so scib's PCR comparison, which weights by variance, gave it 0.57 against LSI instead of 0.
  - CPU: snapATAC2 runs on the other cells with feature weights of one, which gives exactly its embedding of them
    without those components (`tests/python/test_snapatac2.py`).
  - GPU: their rows and D^-1 terms are zero. Clamping their degree to eps, as the port first did, made float32
    Lanczos return NaN and the embedding empty. The degree is sum_f x_if (colsum_f − x_if), exactly 0 for them;
    snapATAC2's x (xᵀ1) − 1 leaves float32 rounding noise.
- **CPU LSI is ARPACK-bound:** on REQ-85978's pooled ATAC object (115,503 × 2.3M, 1.35e9 non-zeros) svds needed
  about 650 iterations. That took 2 h with SciPy's single-threaded products and 36–49 min with the numba ones (8 CPUs,
  depending on the node); cupyx's svds on an L40S took 76 s for the same embedding.
  - A randomized SVD (Halko) did the SVD in 5 min, but the trailing components didn't converge, because the spectrum
    decays slowly. Only 16–27% of 15-NN graphs matched ARPACK's, and scib bio conservation fell from 0.58 to 0.49.
    It is not a drop-in replacement.
- **kNN search is exact on both engines** (scikit-learn's through scanpy's `transformer="sklearn"`,
  rapids-singlecell's `algorithm="brute"`). On PBMC10K (cellgeni/rapids-comparison), brute and sklearn gave the same
  graph; pynndescent, scanpy's default above 4,096 cells, kept 94% of the neighbours (91% between two seeds), and
  rapids' approximate searches 38–98%. rapids-singlecell keeps each cell as its own neighbour at distance 0 in
  `distances`, scanpy does not: both neighbors modules drop the diagonal from both matrices, so the engines agree up
  to float32 ties at the k-th neighbour.
- **GPU UMAPs repeat only on the same GPU model:** on REQ-85978, every phase 10 UMAP computed on tiger22's L40S was
  bit-identical when phase 11 recomputed it there, but 14 of the 15 computed on a `gpu`-queue A100 differed (15-NN
  overlap in the UMAP 0.40–0.86): float32 differences between GPUs, which UMAP's layout amplifies. Compare GPU
  outputs on the same model, by structure rather than coordinates.
- **CPU embeddings can differ between hosts too:** PBMC10K's `seurat_v3` PCA, on the same input, differed by up to
  4.7e-3 (of values up to 23) between a node-11 host and the node that ran phase 12's, and its UMAP placed the DC2
  and non-classical monocytes differently (`docs/methods/selection/hvg.md` says so). Docs text describes structure that
  survives that, or says it may not.
- **pandas 3** makes anndata ≥ 0.12 write strings older readers cannot open: images pin `pandas<3`.
- **anndata 0.13 lists X among the layers,** under the key `None` (`layers: None (.X)`), though the file's `layers`
  group is empty: a check for "no layers" leaves that key out.
- **Spatial neighbour searches span every cell they are given:** pybanksy's `initialize_banksy` has no section
  argument, so PYBANKSY_BANKSY translates each section to the origin and offsets it along x by more than twice the
  largest section's diagonal (`apart()`), which `tests/python/test_pybanksy.py` shows gives exactly each section's
  own graph. ResolVI takes the section as `prepare_data_kwargs={"slice_key": ...}` and scVIVA as `sample_key`.
- **ResolVI trains through Pyro's mixin,** whose argument is `device`, not `devices` ("TrainRunner() got multiple
  values for keyword argument 'devices'"), and asserts that every cell has counts; scVIVA trains like scVI.
- **biVI** (the bivi package, cellgeni/biVI 0.1.1: pachterlab/CGCCP_2023's code at 8e4b6c9, unchanged; not on PyPI,
  so the image installs it from its git tag; `from BIVI import biVI`, the class is `biVI.biVI`):
  - its X is `[unspliced | spliced]`, genes in the same order twice, and the decoder's softmax runs over all 2G
    outputs;
  - the bursty mode's nnNB network loads onto CUDA at import whenever a GPU is visible, so a CPU task must hide
    the GPU;
  - its bursty likelihood's gradient is infinite in float32 when an unspliced mean falls below about 1.4e-13
    (`var1/mu1**2`, a 1/μ³ derivative; cellgeni/biVI#1): one such step turned PBMC10K's weights NaN at epoch 213,
    so `bivi.py` skips steps whose gradients are not all finite and counts them (`skipped_steps`);
  - `get_likelihood_parameters()` works in every mode (the broken copy in `bivae.py` is not the one users call).
- **scib-metrics:** version 0.6.x changed LISI and graph connectivity relative to 0.5.7; never mix their scores.
  jax must be checked to be on the GPU (it falls back silently). kBET is noisy: two GPU runs on the same embedding
  gave 0.462 and 0.489. The other metrics agree to within 1e-4 between runs and between CPU and GPU.

## Working with the maintainer

- **Visible choices** (defaults, figure style, output and module names) are proposed and agreed first, as the design
  rules say. List them before writing the code that settles them.
- **Before redesigning a page, doc or diagram** that the maintainer finds unclear or incomplete, ask what they were
  trying to find out and who it is for, then show several concrete examples (small mock-ups on the real example) to
  choose from; build only what they pick.
- **Upstream issues and replies** are drafted in `.dev/<topic>/` in the maintainer's own voice and posted only after
  they approve the exact text (the `upstream-issue` skill).

## Git and releases

- **Branches:** one branch per phase or feature, merged into `dev`; `main` only moves at releases (fast-forward).
  Push `dev` and the phase or feature branch after each phase (the user's rule since 2026-12-17); push `main` only
  in a release. Opening pull requests or releases needs the user's word.
- **Real data:** every phase ends with a run on REQ-85978's skin organoid data (sheets in `examples/`), resumed from
  `.dev/wt-p5` and checked with `tests/scripts/check_outputs.py`, before it merges into `dev`: the
  `req85978-check` skill.
- **Commits:** atomic (one concern each), with short one-line messages.
- **Versions:** pipeline releases and modules use semver at 0.x (the user's rule): a breaking change bumps the minor
  version (0.1.2 to 0.2.0), anything else the patch, and none goes to 1.0.0 until the user says so.
  - A pipeline release sets `manifest.version`, heads its `CHANGELOG.md` section with the version and date,
    fast-forwards `main`, tags it, and publishes a GitHub release whose notes summarise that section (`gh release
    create <version> --notes-file ...`; the `release` skill has the steps). The first was `0.1.0`, on 2026-12-18; the calendar versions before it (such as
    `26-342`) were never released.
  - Modules are published from `modules/cellgeni/` to the `cellgeni` registry namespace (all at 0.1.0, 2026-12-19).
    Published versions are never changed: bump them.
- **Changelog:** record every user-visible change in `CHANGELOG.md`.
