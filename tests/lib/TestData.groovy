import java.nio.file.Files
import java.nio.file.Paths

/*
 * Helpers for the nf-test pipeline tests.
 */
class TestData {

    // The test samplesheet (tests/data/samplesheet.csv) gives paths relative to the pipeline
    // directory (tests/data/...), as when the pipeline is launched from there. nf-test launches
    // it from its own directory, so link tests/data into that directory, the same way, and
    // return the path of the samplesheet.
    static String samplesheet(String name, String baseDir, String launchDir) {
        def link = Paths.get(launchDir, 'tests', 'data')
        if (!Files.exists(link)) {
            Files.createDirectories(link.parent)
            Files.createSymbolicLink(link, Paths.get(baseDir, 'tests', 'data'))
        }
        return "${baseDir}/tests/data/${name}"
    }

    // Contents of the output files that contain SAVANA call IDs, with each ID replaced by 'ID'.
    // SAVANA numbers its calls (ID_<n>_<n>) in the order its parallel workers finish, so the
    // numbers, and the md5 of these files, change from run to run; the calls themselves do not.
    // Returns relative path -> lines, for the snapshot (the files are in tests/.nftignore).
    static Map<String, List<String>> withoutSavanaIds(String outdir) {
        def root = new File(outdir)
        def files = []
        root.eachFileRecurse { f ->
            def rel = root.toPath().relativize(f.toPath()).toString()
            if (f.isFile() && (rel ==~ /svs\/somatic\/[^\/]+\/[^\/]+\.savana\.somatic\.bedpe/ || rel ==~ /svs\/consensus(_with_sr)?\/[^\/]+\.(txt|bedpe)/)) {
                files << rel
            }
        }
        return files.sort().collectEntries { rel ->
            [rel, new File(root, rel).readLines().collect { line -> line.replaceAll(/ID_\d+_\d+/, 'ID') }]
        }
    }

    // Consensus SVs (the .txt file) as a list of maps column -> value
    static List<Map> consensus(String path) {
        def lines = new File(path).readLines().findAll { it.trim() }
        def header = lines[0].split('\t', -1) as List
        return lines.drop(1).collect { line -> [header, line.split('\t', -1) as List].transpose().collectEntries() }
    }

    // Is there an SV of this type with breakpoints within 200 bp of the given positions?
    static boolean hasSv(List<Map> svs, String svtype, String chr1, int pos1, String chr2, int pos2) {
        return svs.any { sv ->
            sv.SVTYPE == svtype && sv.CHR1 == chr1 && sv.CHR2 == chr2 &&
                Math.abs((sv.POS1 as int) - pos1) <= 200 && Math.abs((sv.POS2 as int) - pos2) <= 200
        }
    }
}
