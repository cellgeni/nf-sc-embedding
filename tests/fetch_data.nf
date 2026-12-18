nextflow.enable.types = true

/*
 * Downloads the test data from iRODS into tests/data, next to the samplesheets and runs sheets that name it (those are
 * in git, the data files are not). tests/data/irods.csv lists each file's path under --irods_root and its MD5;
 * IRODS_GETFILE checks every download against the checksum iRODS stores. Run from the repository root, on the Sanger
 * farm (iRODS login needed):
 *
 *   nextflow run tests/fetch_data.nf
 *
 * Elsewhere, tests/data/make_test_data.py writes the same datasets (its header has the command).
 */

include { IRODS_GETFILE } from '../modules/cellgeni/irods/getfile'

params {
    // path,md5 rows, paths relative to tests/data and to --irods_root
    manifest: Path = "${projectDir}/data/irods.csv"
    // a new data set goes to a new version (v2, ...): a published version never changes
    irods_root: String = '/archive/cellgeni/tests/nf-sc-embedding/v1'
}

workflow {
    main:
    // tuple(meta, iRODS path), 44: [[id: 'rna_mtx/matrix.mtx.gz'], '/archive/.../v1/rna_mtx/matrix.mtx.gz']
    def files = channel.of(params.manifest)
        .flatMap { manifest -> manifest.splitCsv(header: true) }
        .map { row -> tuple([id: row.path], "${params.irods_root}/${row.path}") }

    def fetched = IRODS_GETFILE(files)

    publish:
    data = fetched.file
}

output {
    // into this checkout's tests/data, whatever --outdir says: the samplesheets name the files from the repository root
    data {
        path { meta, file -> file >> "${projectDir}/data/${meta.id}" }
        mode 'copy'
        overwrite true
    }
}
