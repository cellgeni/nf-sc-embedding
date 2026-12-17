---
title: Reruns and -resume
parent: Guides
nav_order: 10
---

# Reruns and -resume
{: .no_toc }

Nextflow keeps every finished task in its work directory and cache. With `-resume`, a new run reuses every task
whose inputs and settings have not changed, and computes the rest.

1. TOC
{:toc}

## After a failure

Fix the cause, then run the same command with `-resume`:

```bash
nextflow run cellgeni/nf-sc-embedding -r main -profile sanger \
    --input samplesheet.csv --runs runs.yml --outdir results -resume
```

Tasks that ran out of memory or time are retried on their own first (with more memory, or a longer queue), so a
run usually stops only for a problem in the data or the settings. [Troubleshooting](../troubleshooting.md) lists the
common ones.

## After a change

`-resume` recomputes only what a change touches:

| You change | Recomputed |
|---|---|
| add a run to the runs sheet | its new tasks, the figures of its datasets, its scores |
| a step's parameter in an entry | that step and the steps after it, for that entry's runs |
| `--plot_color_by` or `--plot_dpi` | the figures only |
| `--scib` turned on | the baselines and the scores |
| a sample's file | everything of the datasets that contain it |
| `--seed` | every step that reads it: PCA, LSI, spectral, UMAP, scib subsample |

Runs that share a task share it across reruns too: a new grid that contains the defaults reuses the default run's
tasks.

## Rules of -resume

- **Launch from the same folder.** The cache is in `.nextflow/` of the folder you launched from, and a task's hash
  includes the absolute path of its scripts: a checkout of the pipeline elsewhere recomputes every task.
- **Keep the work directory.** `-w` (default `work/`) holds the tasks' files; deleting it, or a cleanup of it, means
  computing them again.
- **Give the session** with `-resume <session id>` to resume an older run than the last one (`nextflow log` lists
  them).
- **A pipeline update** that changes a module's script recomputes that module's tasks and everything after them.

## Outputs of a rerun

The output folder is written again from the run's results: files of the current run replace those of the last one.
Files of runs you have removed from the runs sheet stay in the folder; start from an empty `--outdir` to have only
the current runs.
