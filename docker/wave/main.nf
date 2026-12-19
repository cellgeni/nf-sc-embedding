// Requests the Seqera Containers (Wave) builds of the conda images and prints their names (see docker/README.md):
//   cd docker/wave && nextflow inspect main.nf -concretize
process SCANPY_IMAGE {
    conda "${projectDir}/../scanpy/environment.yml"

    script:
    'true'
}

process SNAPATAC2_IMAGE {
    conda "${projectDir}/../snapatac2/environment.yml"

    script:
    'true'
}

process HARMONYPY_IMAGE {
    conda "${projectDir}/../harmonypy/environment.yml"

    script:
    'true'
}

process MUON_IMAGE {
    conda "${projectDir}/../muon/environment.yml"

    script:
    'true'
}

process SCVI_TOOLS_IMAGE {
    conda "${projectDir}/../scvi-tools/environment.yml"

    script:
    'true'
}

process PYBANKSY_IMAGE {
    conda "${projectDir}/../pybanksy/environment.yml"

    script:
    'true'
}

process SCANPY_1_13_IMAGE {
    conda "${projectDir}/../scanpy-1.13/environment.yml"

    script:
    'true'
}

process SCIB_METRICS_IMAGE {
    conda "${projectDir}/../scib-metrics/environment.yml"

    script:
    'true'
}

process OPENTSNE_IMAGE {
    conda "${projectDir}/../opentsne/environment.yml"

    script:
    'true'
}

workflow {
    SCANPY_IMAGE()
    SNAPATAC2_IMAGE()
    HARMONYPY_IMAGE()
    MUON_IMAGE()
    SCVI_TOOLS_IMAGE()
    PYBANKSY_IMAGE()
    SCANPY_1_13_IMAGE()
    SCIB_METRICS_IMAGE()
    OPENTSNE_IMAGE()
}
