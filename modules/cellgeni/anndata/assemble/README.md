# cellgeni/anndata/assemble

Writes a dataset object with embeddings from other objects in obsm, matched by cell name: a copy of the dataset
object, or with `--slim` its obs and obsm only. A JSON and a CSV per group list the entries, with extra fields and
every step summary of each; with `--arrays` each entry is also written as a numpy file, and kNN graphs as scipy npz
files.

Part of [cellgeni/nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding). The module takes one record and emits
one record (nf-core typed-records convention); `meta` passes through unchanged.

## Usage

```groovy
include { ANNDATA_ASSEMBLE } from './modules/cellgeni/anndata/assemble'

ANNDATA_ASSEMBLE(channel.of(record(id: …, meta: …, adata: …, embeddings: …, names: …, keys: …, targets: …, fields: …, groups: …, summaries: …, summary_names: …, anndata_assemble_args: …, output_prefix: …)))
```

## Input

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `adata` | file | Dataset object (.h5ad, or a .zarr store). |
| `embeddings` | file | Objects holding the entries (slim or not: only the cell names and one obsm entry, or the obsp graph, are read). |
| `names` | list | Entry names, in the order of embeddings: unique within a group, without '/'. An obsm entry is written as obsm['X_<name>'] by default (a name that starts with X_ is used as it is). |
| `keys` | list | Optional obsm key to take from each object, in the order of embeddings (default: each object's first entry). `obsp` marks a graph: the object's obsp connectivities and distances, written only as arrays (needs `--arrays`), never in the object. |
| `targets` | list | Optional obsm key each entry is written under, in the order of embeddings (default X_<name>); unique across entries, ignored for a graph. An entry the dataset object already has is replaced, with a warning. |
| `fields` | list | Optional extra listing columns of each entry, in the order of embeddings: name=value pairs joined by ';' (e.g. `route=gex:pca;task=pca-03`), or an empty string. A field named like a fixed column is refused. |
| `groups` | list | Optional listing each entry goes in, in the order of embeddings: `<prefix>.<group>.csv` and `.json`, and its arrays in `<prefix>.arrays/<group>/`. |
| `summaries` | file | Optional step summaries (JSON). An entry's are in its listing's `steps`, in the order given; its last gives device and runtime_s. |
| `summary_names` | list | Optional entry of each summary, in the order of summaries (`<group>/<name>` with groups), so an entry has any number of them. Without it, summaries has one per entry, in the order of embeddings. |
| `anndata_assemble_args` | string | Optional per-item options: `--slim` keeps only the dataset's obs and the obsm entries; `--arrays` also writes each entry as a numpy or npz file. ext.args, set by users, replaces them. |
| `output_prefix` | string | Optional output name prefix (default id). |

## Output

| Field | Type | Description |
|---|---|---|
| `id` | string | Item id; default output name. |
| `meta` | record | Optional metadata, passed through unchanged. Pipelines may set `meta.engine` (cpu|gpu). |
| `assembled` | file | The assembled object, `<prefix>.h5ad`. |
| `listings` | file | One JSON per group, `<prefix>.<group>.json` (without groups `<prefix>.json`): n_obs, slim, and the entries, each with its CSV row's values (fields included) plus source, source_key (the obsm key read, or obsp) and steps (its summaries, in order). |
| `tables` | file | One CSV per group, `<prefix>.<group>.csv` (without groups `<prefix>.csv`), a row per entry: name, key, the fields, n_dims, n_missing, device, runtime_s (a graph has no key or n_dims; a cell is empty where a row has no value). |
| `arrays` | directory | With `--arrays`: `<prefix>.arrays/`, with `obs_names.txt`, the cell names in the object's order, and each entry in that order: `<group>/<name>.npy` (float32, NaN where a cell has no value), or a graph's `<group>/<name>.connectivities.npz` and `<group>/<name>.distances.npz` (scipy CSR, float32; a cell without a value has an empty row and column). Without groups, `<target>.npy` and `<name>.*.npz`. |

Versions go to the `versions` topic: `record(process, tool, version)`.

## Arguments

Pipelines pass tool options in the input record's `*_args` field. Users override them with `ext.args` in their
own configuration, which replaces the record's value; `ext.prefix` likewise replaces `output_prefix`.
