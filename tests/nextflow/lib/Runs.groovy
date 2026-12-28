import groovy.json.JsonSlurper
import java.util.zip.GZIPInputStream

/** Reads and checks what a test run left behind */
class Runs {

    /** Calls of the fake mprasuite: 'command.library' or 'command.replicate' -> [preset, overrides, options, files] */
    static Map calls(launchDir) {
        def files = new File("$launchDir/calls").listFiles().sort { it.name }
        return files.collectEntries { file ->
            def call = new JsonSlurper().parse(file)
            call.files = call.files.collectEntries { option, content -> [option, option == 'samples' ? content : content.collect { shorten(it) }] }
            return [file.name - '.json', call]
        }
    }

    /** Calls of the commands that take a preset */
    static Map presetCalls(Map calls) {
        return calls.findAll { name, call -> !(name.tokenize('.')[0] in ['qc-match', 'report']) }
    }

    /** Test data keep their directory, because two lanes may have the same name; task outputs are in random directories */
    private static String shorten(String path) {
        return path.contains('/tests/nextflow/data/') ? path.replaceAll('.*/tests/nextflow/data/', '') : path.tokenize('/').last()
    }

    /** Files below a directory, relative to it */
    static List published(directory) {
        def root = new File(directory.toString())
        def found = []
        root.eachFileRecurse { file -> if (file.file) found << root.toPath().relativize(file.toPath()).toString() }
        return found.sort()
    }

    static List<String> lines(path) {
        def file = new File(path.toString())
        def stream = file.name.endsWith('.gz') ? new GZIPInputStream(file.newInputStream()) : file.newInputStream()
        return stream.withReader { it.readLines() }
    }

    /** Rows of a trace file as maps */
    static List<Map> trace(path) {
        def rows = lines(path).collect { it.split('\t') as List }
        return rows.drop(1).collect { [rows[0], it].transpose().collectEntries() }
    }

    /** Number of completed tasks of each process */
    static Map<String, Integer> processes(metaDir) {
        return trace("$metaDir/trace.csv").findAll { it.status == 'COMPLETED' }.countBy { it.name.replaceAll(/.*:([A-Z_]+) .*/, '$1') }
    }

    /** Runs the pipeline of a test again with -resume, and returns the trace of that second run */
    static List<Map> resume(projectDir, launchDir, metaDir, String... options) {
        def tasks = "$launchDir/resume_${System.nanoTime()}.txt"
        def command = ['nextflow', 'run', "$projectDir/main.nf", '-c', "$projectDir/tests/nextflow/nextflow.config",
            '-params-file', "$metaDir/params.json", '-w', "$launchDir/work", '-with-trace', tasks, '-resume', *options]*.toString()
        def process = new ProcessBuilder(command).directory(new File(launchDir.toString())).redirectErrorStream(true).start()
        def output = process.inputStream.text
        assert process.waitFor() == 0 : output
        return trace(tasks)
    }

    /** Fails unless `mprasuite compare` finds that a result reproduces the expected one */
    static void compare(String kind, String expected, String actual, String... options) {
        def command = ['tests/nextflow/source/mprasuite', 'compare', '--kind', kind, '--expected', expected, '--actual', actual, *options]
        def process = new ProcessBuilder(command).redirectErrorStream(true).start()
        def output = process.inputStream.text
        assert process.waitFor() == 0 : "$actual\n$output"
    }

    /** What data/samplesheet.csv, or the legacy lists with the same content, must lead to */
    static void checkCompleteRun(launchDir, outputDir) {
        def calls = calls(launchDir)
        assert calls.keySet() == [
            'match.OLA', 'qc-match.OLA',
            'count-barcodes.plasmid_r1', 'count-barcodes.plasmid_r2', 'count-barcodes.K562_r1', 'count-barcodes.K562_r2', 'count-barcodes.HepG2_r1',
            'count-compile.OLA', 'qc-count.OLA', 'model.OLA', 'report.OLA',
        ] as Set
        assert calls['match.OLA'].files == [
            reads1: ['fastq/OLA_S1_L001_R1_001.fastq', 'fastq/OLA_S1_L002_R1_001.fastq'],
            reads2: ['fastq/OLA_S1_L001_R2_001.fastq', 'fastq/OLA_S1_L002_R2_001.fastq'],
            reference: ['reference.fa'],
        ]
        // Lanes of a replicate in table order, although both files have the same name
        assert calls['count-barcodes.plasmid_r1'].files == [fastq: ['fastq/plasmid_r1.fastq', 'topup/plasmid_r1.fastq']]
        assert calls['count-barcodes.K562_r2'].files == [fastq: ['fastq/K562_r2.fastq']]
        assert calls['count-compile.OLA'].files == [
            dictionary: ['OLA.merged.match.enh.mapped.barcode.ct.parsed.gz'],
            samples: [
                'replicate\tcelltype\tmaterial',
                'plasmid_r1\tDNA\tDNA', 'plasmid_r2\tDNA\tDNA', 'K562_r1\tK562\tRNA', 'K562_r2\tK562\tRNA', 'HepG2_r1\tHepG2\tRNA',
            ],
        ]
        assert calls['model.OLA'].files == [counts: ['OLA.count.gz'], condition: ['OLA_condition.txt'], attributes: ['attributes.tsv']]
        assert calls['model.OLA'].options.subMap('neg-ctrl', 'pos-ctrl') == ['neg-ctrl': 'negCtrl', 'pos-ctrl': 'expCtrl']
        presetCalls(calls).each { name, call -> assert [name, call.preset, call.overrides] == [name, 'v2', [:]] }

        // The reads of each replicate reach the count table under its own name
        def table = lines("$outputDir/OLA/count/OLA.count.gz")
        assert table[0] == 'Barcode\tOligo\tplasmid_r1\tplasmid_r2\tK562_r1\tK562_r2\tHepG2_r1'
        assert table[1] == "plasmid_r1: '@plasmid_r1\\nACGT\\n+\\nIIII\\n@plasmid_r1 topup\\nACGT\\n+\\nIIII\\n'"
        assert table[3] == "K562_r1: '@K562_r1\\nACGT\\n+\\nIIII\\n'"
    }
}
