---
title: Developers
nav_order: 12
has_children: true
---

# Developers

For changing the pipeline or its modules. The maintainer notes in
[`AGENTS.md`](https://github.com/cellgeni/nf-sc-embedding/blob/main/AGENTS.md) hold the design rules, conventions
and known gotchas in full; these pages explain the design and the tests.

| Page | Read it when |
|---|---|
| [Architecture](architecture.md) | You want to know why the pipeline is built as it is: datasets, routes, records, modules, outputs, the phases so far |
| [Data flow](flow.md) | You are reading or changing a workflow: every channel on one running example, a glossary, one sample traced to its files |
| [Testing](testing.md) | You are about to commit: lint, module tests, Python tests, test profiles |
| [Roadmap](roadmap.md) | You want to know what comes next: each release after 0.1.0, what it must settle first, methods not yet scheduled |

## Repository layout

```
main.nf                   params {}, the entry workflow (includable), output {}
workflows/routes.nf       routes, steps, run planning, every tool's arguments
workflows/types.nf        the pipeline's record types, documented once
subworkflows/local/       ingest, datasets, from_embeddings, embed_gex, embed_atac, visualise, evaluate, assemble
modules/cellgeni/<tool>/<step>/   main.nf, meta.yml, README.md, resources/usr/bin/ (scripts), tests/
conf/                     base.config (labels, retries, GPU), modules.config (resources), sanger.config, test*.config
assets/                   the schemas of the samplesheet, runs sheet and embeddings sheet
nextflow_schema.json      the parameters
docker/<image>/           container specs
tests/                    synthetic test data and its generator, Python tests of the module scripts
docs/                     this site
```

## Design rules, in short

- **Routes are principles, not tools:** a route chains method-level steps, so the tool behind a step can change
  without renaming the route. Routes that share a step share its task.
- **Records carry what later steps need.** A join only puts a module's output back on its input record.
- **The data path uses channel operators;** Groovy functions plan from the runs sheet and check rows.
- **`main.nf` is includable:** its `params` block is the input and its `output` block the output.
- **One module alias per case, with fixed arguments.** The workflow builds every tool's arguments
  (`workflows/routes.nf`); `conf/modules.config` holds only resources.
- **No silent mismatches:** the sheets must agree, and the pipeline fails early and says why.
- **Visible choices are agreed first:** defaults, figure style and output names are proposed and agreed, not settled
  inside a module.
- **Compute once:** a shared task runs once and fans out to its runs.

## Adding a route

A route touches:

1. `routeSteps()` and `stepParams()` in `workflows/routes.nf`, and the step `defaults` map in `main.nf`;
2. an `*Args` builder in `workflows/routes.nf`;
3. a branch in `subworkflows/local/embed_<modality>`;
4. the `params` block, `nextflow_schema.json` and `assets/schema_runs.json` (every runs-schema property carries
   nf-schema's `meta`);
5. a method page under [Embedding](../methods/embedding/index.md), and `CHANGELOG.md`.

## Modules

Modules take one record and emit one, and declare only what they use: no `meta`, an `nnz` field where config sizes
memory by it, and `<tool>_<step>_args` and `output_prefix` fields resolved in an `ext` block. GPU code has modules of
its own, named by tool (`rapidssinglecell/pca`, `cupy/lsi`, …), which set `accelerator 1`; the workflow sends each
task to its step's CPU or GPU module by the task's resolved engine. `scibmetrics/benchmark`, one image for both
engines, takes an `engine` input. Module scripts in `resources/usr/bin/` are self-contained.
Modules use semver at 0.x: a breaking change bumps the minor version (0.1.2 to 0.2.0), anything else the patch. They
are published to the `cellgeni` namespace of the Nextflow module registry; a published version is never changed.

## Branches and releases

- One branch per feature, merged into `dev`; `main` moves only at releases, by fast-forward.
- Atomic commits with short one-line messages.
- Pipeline releases use semantic versions at 0.x, as modules do: a breaking change bumps the minor version, anything
  else the patch. A release fast-forwards `main` and tags it (`0.1.0`).
- Every user-visible change goes in `CHANGELOG.md`.
