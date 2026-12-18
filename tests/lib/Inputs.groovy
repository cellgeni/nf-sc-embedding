import java.nio.file.Files
import java.nio.file.Path

/*
 * The pipeline tests' inputs (tests/main.nf.test, tests/gpu.nf.test): nf-test loads the classes in tests/lib.
 */
class Inputs {

    // nf-test launches Nextflow in the test's own folder, where the sheets' paths (relative to the repository root)
    // do not resolve, and 0.9.5 parses a stage block but never stages it: link tests/data into launchDir instead
    static void link(Object baseDir, Object launchDir) {
        def link = Path.of("${launchDir}", 'tests', 'data')
        if (Files.exists(link)) {
            return
        }
        Files.createDirectories(link.parent)
        Files.createSymbolicLink(link, Path.of("${baseDir}", 'tests', 'data').toAbsolutePath())
    }
}
