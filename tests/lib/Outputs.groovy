import groovy.io.FileType

/*
 * Helpers for the pipeline tests (tests/main.nf.test, tests/gpu.nf.test): nf-test loads the classes in tests/lib.
 */
class Outputs {

    // Every published file under outdir, relative and sorted: the layout, which the tests snapshot
    static List<String> files(String outdir) {
        def root = new File(outdir).toPath()
        def found = []
        root.toFile().eachFileRecurse(FileType.FILES) { f -> found << root.relativize(f.toPath()).toString() }
        return found.sort()
    }

    // Every dataset's id, folder and number of cells (index/datasets.csv), sorted: which the tests snapshot
    static List<String> datasets(String outdir) {
        return rows("${outdir}/index/datasets.csv").collect { r -> "${r.id} ${r.dir} ${r.n_obs}".toString() }.sort()
    }

    // The rows of a CSV file as maps; fields may be quoted, with "" for a quote
    static List<Map<String, String>> rows(String path) {
        def lines = new File(path).readLines().findAll { line -> line }
        def header = split(lines[0])
        return lines.drop(1).collect { line -> [header, split(line)].transpose().collectEntries { kv -> [kv[0], kv[1]] } }
    }

    private static List<String> split(String line) {
        def fields = []
        def field = new StringBuilder()
        def quoted = false
        for (int i = 0; i < line.length(); i++) {
            def c = line.charAt(i)
            if (quoted && c == '"' && i + 1 < line.length() && line.charAt(i + 1) == '"') {
                field.append('"')
                i++
            } else if (c == '"') {
                quoted = !quoted
            } else if (c == ',' && !quoted) {
                fields << field.toString()
                field.setLength(0)
            } else {
                field.append(c)
            }
        }
        fields << field.toString()
        return fields
    }

    // tests/scripts/check_outputs.py on outdir (the layout and index contract): its exit status and output
    static Map check(String projectDir, String outdir) {
        def process = ['python3', "${projectDir}/tests/scripts/check_outputs.py", outdir].execute()
        def output = new StringBuffer()
        process.waitForProcessOutput(output, output)
        return [status: process.exitValue(), output: output.toString()]
    }
}
