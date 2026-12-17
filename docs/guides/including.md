---
title: Including the pipeline
parent: Guides
nav_order: 9
---

# Including the pipeline
{: .no_toc }

`main.nf` is also a workflow other Nextflow pipelines can call: its `params` block is its input and its output block
its output, so a pipeline such as nf-metacells passes the samplesheet as a channel and gets the results back as
channels, without a second Nextflow run.

1. TOC
{:toc}

## Calling it

Check out a release next to your pipeline (as a git submodule, for instance) and include its entry workflow:

```groovy
nextflow.enable.types = true

include { workflow as SC_EMBEDDING } from './nf-sc-embedding/main.nf'

workflow {
    main:
    rows = channel.of(
        record(id: 'S1', dataset: 'all', gex: file('S1.h5ad'), atac: null, metadata: null, split_by: null),
        record(id: 'S2', dataset: 'all', gex: file('S2.h5ad'), atac: null, metadata: null, split_by: null)
    )
    run = SC_EMBEDDING(record(input: rows, runs: file('runs.yml'), barcode_delimiter: '_', engine: 'cpu'))

    run.embeddings.view { e -> "${e.id}: ${e.embedding_npy}" }
}
```

- **The argument is a record of parameters,** by their pipeline names. Those it leaves out take their defaults;
  `input` is a channel of samplesheet rows (`Row` records), or give `embeddings` instead
  ([Starting from embeddings](from-embeddings.md)).
- **The result is a record of channels,** one per output: `datasets`, `embeddings`, `runs`, `plots`, `scores`, `scib`,
  `master`, `assembled`, `processed` (the matrix each embedding read), `processed_listings` and `versions`. Their
  record types are in `workflows/types.nf`; [Outputs](../reference/outputs.md) describes the files.
- **Help, parameter validation and the parameter summary** run only when nf-sc-embedding is launched on its own,
  so the including pipeline validates its own parameters.

## What the including pipeline provides

- **Its own configuration:** the modules bring their containers, but resources, retries and the GPU settings come
  from nf-sc-embedding's `conf/` files only when it is launched itself. Include `conf/base.config` and
  `conf/modules.config` (and `conf/sanger.config` on the farm) from your `nextflow.config`, or set your own.
- **Its own publishing:** the channels are returned, not published. Publish what you need in your output block.

## Rules that keep it includable

When `main.nf` is included, `projectDir` is the including pipeline's folder and `params` are its params. So
nf-sc-embedding finds its own files from `moduleDir`, and its helpers in `workflows/` never read `params`: `main.nf`
passes the values in. New code keeps to that ([Developers](../developers/index.md)).
