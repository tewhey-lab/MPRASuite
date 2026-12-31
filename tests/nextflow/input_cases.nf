// Every way the inputs can be wrong, and the message it must give. Run by inputs.nf.test.

include { planLibraries } from '../../subworkflows/local/inputs'

// Writes a table with absolute FASTQ paths and returns its path
def table(name, lines) {
    def path = file("${workflow.launchDir}/tables/${name}")
    path.parent.mkdirs()
    path.text = lines.join('\n').replace('FQ/', "${projectDir}/data/fastq/") + '\n'
    return path.toString()
}

def packed(path) {
    def target = file("${path}.gz")
    new java.util.zip.GZIPOutputStream(target.newOutputStream()).withWriter { writer -> writer.write(file(path).text) }
    return target.toString()
}

def problemsOf(values) {
    try {
        planLibraries(values)
    }
    catch (e) {
        return rootCause(e).message.readLines().drop(1)*.replaceFirst('  - ', '')
    }
    return []
}

def rootCause(e) {
    return e.cause ? rootCause(e.cause) : e
}

workflow {
    def data = "${projectDir}/data"
    def sheet = "${data}/samplesheet.csv"
    def reference = "${data}/reference.fa"
    def attributes = "${data}/attributes.tsv"
    def dictionary = "${data}/dictionary.ct.parsed"
    def counts = "${data}/OLA.count"
    def condition = "${data}/OLA_condition.txt"
    def header = 'library,step,replicate,celltype,material,fastq_1,fastq_2'
    def plasmid = 'OLA,count,p1,DNA,DNA,FQ/plasmid_r1.fastq,'

    // name: [parameters, exactly the expected problems]
    def cases = [
        // files
        'samplesheet missing': [[input: '/nowhere/sheet.csv'], ['--input: no such file: /nowhere/sheet.csv']],
        'samplesheet is a directory': [[input: data], ["--input: is a directory, not a file: ${data}"]],
        'reference missing': [[input: sheet, reference: '/nowhere/ref.fa'], ['--reference: no such file: /nowhere/ref.fa']],
        'FASTQ missing, two of them': [
            [input: table('a.csv', [header, plasmid, 'OLA,count,k1,K562,RNA,/nowhere/k1.fastq.gz,', 'OLA,count,k2,K562,RNA,k2.fastq.gz,']), dictionary: dictionary],
            ['a.csv line 3: no such file: /nowhere/k1.fastq.gz', "a.csv line 4: no such file: ${workflow.launchDir}/tables/k2.fastq.gz"],
        ],
        'FASTQ name with a comma': [
            [count_acc_id: table('b.txt', ["${table('lane1,lane2.fastq', ['@read'])} p1 DNA DNA"]), library: 'OLA', dictionary: dictionary],
            ["b.txt line 1: 'lane1,lane2.fastq' contains a space, comma or other special character; rename or link the file"],
        ],

        // samplesheet layout
        'header wrong': [
            [input: table('c.csv', ['library,step,fastq1', 'OLA,match,x'])],
            ["c.csv: the header must have the columns library, step, fastq_1 and may have fastq_2, replicate, celltype, material, separated by commas; it is 'library,step,fastq1'"],
        ],
        'header only': [[input: table('d.csv', [header])], ['d.csv: there are no rows below the header']],
        'too few columns': [[input: table('e.csv', [header, 'OLA,count,p1,DNA,DNA,FQ/plasmid_r1.fastq']), dictionary: dictionary], ['e.csv line 2: 6 columns, but the header has 7']],
        'value beyond the header': [
            [input: table('u.csv', ["${header},", 'OLA,count,p1,DNA,DNA,FQ/plasmid_r1.fastq,,note']), dictionary: dictionary],
            ['u.csv line 2: a value is in a column that has no name in the header'],
        ],
        'step misspelt': [[input: table('f.csv', [header, 'OLA,cuont,p1,DNA,DNA,FQ/plasmid_r1.fastq,'])], ["f.csv line 2: step must be match or count, not 'cuont'"]],
        'match row without read 1': [
            [input: table('g1.csv', [header, 'OLA,match,,,,,FQ/OLA_S1_L001_R2_001.fastq']), reference: reference],
            ['g1.csv line 2: fastq_1 is empty; a match row needs it'],
        ],
        'match row without read 2': [
            [input: table('g.csv', [header, 'OLA,match,,,,FQ/OLA_S1_L001_R1_001.fastq,']), reference: reference],
            ['g.csv line 2: fastq_2 is empty; a match row needs it'],
        ],
        'count row with read 2 and no cell type': [
            [input: table('h.csv', [header, 'OLA,count,p1,,DNA,FQ/plasmid_r1.fastq,FQ/plasmid_r2.fastq']), dictionary: dictionary],
            ['h.csv line 2: celltype is empty; a count row needs it', 'h.csv line 2: fastq_2 must be empty in a count row'],
        ],
        'names and material': [
            [input: table('i.csv', [header, 'OLA,count,p 1,DNA,plasmid,FQ/plasmid_r1.fastq,', 'OLA,count,k1,DNA,RNA,FQ/K562_r1.fastq,']), dictionary: dictionary],
            [
                "i.csv line 2: replicate 'p 1' may contain only letters, digits, dot, underscore and hyphen",
                "i.csv line 2: material must be DNA or RNA, not 'plasmid'",
                'i.csv line 3: cell type DNA is the plasmid or genomic reference and cannot have material RNA',
            ],
        ],

        // replicates and lanes
        'one replicate name for two samples': [
            [input: table('j.csv', [header, plasmid, 'OLA,count,r1,K562,RNA,FQ/K562_r1.fastq,', 'OLA,count,r1,HepG2,RNA,FQ/HepG2_r1.fastq,']), dictionary: dictionary],
            ['library OLA: replicate r1 is used for different samples: K562 RNA, HepG2 RNA'],
        ],
        'lane listed twice': [
            [input: table('k.csv', [header, plasmid, plasmid]), dictionary: dictionary, step: 'count'],
            ["library OLA: ${data}/fastq/plasmid_r1.fastq is listed 2 times for p1, so its reads would be counted 2 times"],
        ],
        'read 1 and read 2 lanes in different order': [
            [match_acc_id: table('l.txt', ['FQ/OLA_S1_L001_R1_001.fastq OLA_r1', 'FQ/OLA_S1_L002_R1_001.fastq OLA_r1', 'FQ/OLA_S1_L002_R2_001.fastq OLA_r2', 'FQ/OLA_S1_L001_R2_001.fastq OLA_r2']), reference: reference],
            [
                'library OLA: OLA_S1_L001_R1_001.fastq is paired with OLA_S1_L002_R2_001.fastq; list read 1 and read 2 files in the same lane order',
                'library OLA: OLA_S1_L002_R1_001.fastq is paired with OLA_S1_L001_R2_001.fastq; list read 1 and read 2 files in the same lane order',
            ],
        ],
        'read 1 given twice': [
            [input: table('v.csv', [header, 'OLA,match,,,,FQ/OLA_S1_L001_R1_001.fastq,FQ/OLA_S1_L001_R1_001.fastq']), reference: reference],
            ["library OLA: ${data}/fastq/OLA_S1_L001_R1_001.fastq is given as both read 1 and read 2"],
        ],
        'no DNA replicate': [
            [input: table('m.csv', [header, 'OLA,count,k1,K562,RNA,FQ/K562_r1.fastq,']), dictionary: dictionary, attributes: attributes],
            ['library OLA: there is no DNA replicate to compare the RNA with'],
        ],
        'several DNA references': [
            [input: table('n.csv', [header, 'OLA,count,a,K562.gDNA,DNA,FQ/plasmid_r1.fastq,', 'OLA,count,b,HepG2.gDNA,DNA,FQ/plasmid_r2.fastq,', 'OLA,count,k,K562,RNA,FQ/K562_r1.fastq,']), dictionary: dictionary, attributes: attributes],
            ['library OLA: the DNA replicates have several cell types (K562.gDNA, HepG2.gDNA). Give all of them the cell type DNA. If each belongs to other RNA replicates, make each group a library of its own'],
        ],
        'DNA replicates with two labels': [
            [count_acc_id: table('w.txt', ['FQ/plasmid_r1.fastq p1 DNA DNA', 'FQ/plasmid_r2.fastq p2 Plasmid DNA', 'FQ/K562_r1.fastq k1 K562 RNA']), library: 'OLA', dictionary: dictionary],
            ['library OLA: the DNA replicates have several cell types (DNA, Plasmid). Give all of them the cell type DNA. If each belongs to other RNA replicates, make each group a library of its own'],
        ],
        'byte-order mark in a legacy list': [
            [count_acc_id: table('x.txt', ['\uFEFFFQ/plasmid_r1.fastq p1 DNA DNA', 'FQ/K562_r1.fastq k1 K562 RNA']), library: 'OLA', dictionary: dictionary],
            [],
        ],
        'library name with a space': [
            [library: 'OL A', counts: counts, attributes: attributes, condition: condition],
            ["library 'OL A' may contain only letters, digits, dot, underscore and hyphen"],
        ],

        // legacy lists
        'lane counts differ': [
            [match_acc_id: table('o.txt', ['FQ/OLA_S1_L001_R1_001.fastq OLA_r1', 'FQ/OLA_S1_L001_R2_001.fastq OLA_r2', 'FQ/OLA_S1_L002_R1_001.fastq OLA_r1']), reference: reference],
            ['o.txt: library OLA has 2 read 1 but 1 read 2 files'],
        ],
        'legacy names without _r1 or _r2': [
            [match_acc_id: table('p.txt', ['FQ/OLA_S1_L001_R1_001.fastq OLA']), reference: reference],
            ["p.txt line 1: the second column must end in _r1 or _r2, not 'OLA'"],
        ],
        'legacy count list with three columns': [
            [count_acc_id: table('q.txt', ['FQ/plasmid_r1.fastq Plasmid DNA']), library: 'OLA', dictionary: dictionary],
            ['q.txt line 1: expected 4 columns (FASTQ path, replicate, cell type, DNA or RNA), found 3'],
        ],
        'legacy count list without a library': [
            [count_acc_id: "${data}/count_acc_id.txt", dictionary: dictionary],
            ['--count_acc_id does not say which library it belongs to: add --library'],
        ],
        'legacy pattern that matches nothing': [
            [match_acc_id: table('t.txt', ['FQ/OLA_S1_L00[8-9]_R1_001.fastq OLA_r1', 'FQ/OLA_S1_L001_R2_001.fastq OLA_r2']), reference: reference],
            ["t.txt line 1: no such file: ${data}/fastq/OLA_S1_L00[8-9]_R1_001.fastq"],
        ],
        'library not in the legacy list': [
            [match_acc_id: "${data}/match_acc_id.txt", library: 'OLX', reference: reference],
            ["--library OLX is not in ${data}/match_acc_id.txt, which lists OLA"],
        ],
        'samplesheet and legacy list': [
            [input: sheet, match_acc_id: "${data}/match_acc_id.txt"],
            ['give either --input or --match_acc_id/--count_acc_id, not both'],
        ],

        // files of a library
        'nothing given': [[:], ['no library to work on: give --input, --libraries, --match_acc_id, --count_acc_id with --library, or --counts with --library']],
        'library with two rows': [
            [libraries: table('r.csv', ['library,reference', 'OLA,', 'OLA,'])],
            ['r.csv: library OLA has 2 rows; it can have one'],
        ],
        'one count table for two libraries': [
            [input: "${data}/two_libraries.csv", counts: counts, condition: condition],
            ['--counts and --condition belong to one library, but there are 2 (OLA, OLB); use --libraries'],
        ],
        'condition without counts': [
            [input: sheet, dictionary: dictionary, condition: condition],
            ['library OLA: --condition describes the columns of --counts, which is not given'],
        ],
        'condition separated by spaces': [
            [library: 'OLA', counts: counts, attributes: attributes, condition: table('space_condition.txt', ['plasmid_r1 DNA', 'K562_r1 K562'])],
            [
                'space_condition.txt line 1: expected 2 tab-separated columns (replicate, cell type), found 1',
                'space_condition.txt line 2: expected 2 tab-separated columns (replicate, cell type), found 1',
            ],
        ],
        'condition without DNA': [
            [library: 'OLA', counts: counts, attributes: attributes, condition: table('s_condition.txt', ['Plasmid_r1\tPlasmid', 'K562_r1\tK562'])],
            ['library OLA: s_condition.txt has no replicate of cell type DNA, only Plasmid, K562; label the plasmid replicates DNA'],
        ],
        'cell type that cannot be part of a file name': [
            [library: 'OLA', counts: counts, attributes: attributes, condition: table('y_condition.txt', ['plasmid_r1\tDNA', 'K562_r1\tK562(dox)'])],
            ["library OLA: cell type 'K562(dox)' in y_condition.txt may contain only letters, digits, dot, underscore and hyphen"],
        ],
        'counts by oligo for MPRAnalyze': [
            [library: 'OLA', counts: "${packed(table('by_oligo.tsv', ['Oligo\tplasmid_r1\tK562_r1', 'oligo1\t1\t1']))},${packed(table('good.tsv', [file(counts).text]))}", attributes: attributes, condition: condition, mpranalyze: true],
            ['library OLA: --mpranalyze needs counts by barcode, but by_oligo.tsv.gz has no column Barcode'],
        ],
        'counts by oligo for the barcode model': [
            [library: 'OLA', counts: table('by_oligo3.tsv', ['Oligo\tplasmid_r1\tK562_r1', 'oligo1\t1\t1']), attributes: attributes, condition: condition, barcode_model: true],
            ['library OLA: --barcode_model needs counts by barcode, but by_oligo3.tsv has no column Barcode'],
        ],
        'counts by oligo for mpralm': [
            [library: 'OLA', counts: table('by_oligo2.tsv', ['Oligo\tplasmid_r1\tK562_r1', 'oligo1\t1\t1']), attributes: attributes, condition: condition, mpralm: true],
            [],
        ],

        // steps
        'match requested without reference': [[input: sheet, step: 'match'], ['library OLA: cannot run match: --reference is missing']],
        'match requested with a dictionary': [
            [input: sheet, reference: reference, dictionary: dictionary, step: 'match,count'],
            ['library OLA: cannot run match: dictionary.ct.parsed replaces it'],
        ],
        'count requested without a dictionary': [[input: sheet, step: 'count'], ['library OLA: cannot run count: there is no dictionary: give --dictionary or run match']],
        'count requested with counts': [
            [input: sheet, counts: counts, condition: condition, dictionary: dictionary, step: 'count'],
            ['library OLA: cannot run count: OLA.count replaces it'],
        ],
        'model requested without attributes': [
            [input: sheet, dictionary: dictionary, step: 'count,model'],
            ['library OLA: cannot run model: --attributes is missing'],
        ],
        'model requested without counts': [
            [input: sheet, attributes: attributes, step: 'model'],
            ['library OLA: cannot run model: there are no counts: give --counts and --condition, or run count'],
        ],
        'model requested without condition': [
            [library: 'OLA', counts: counts, attributes: attributes, step: 'model'],
            ['library OLA: cannot run model: --condition is missing'],
        ],
        'inputs allow nothing': [
            [input: sheet],
            ['library OLA: nothing to run. match: --reference is missing. count: there is no dictionary: give --dictionary or run match. model: --attributes is missing; there are no counts: give --counts and --condition, or run count'],
        ],
    ]

    def failed = cases.findAll { _name, definition -> problemsOf(definition[0]) != definition[1]*.toString() }
    failed.each { name, definition ->
        println("CASE ${name}\n  expected: ${definition[1].join('\n            ')}\n  got:      ${problemsOf(definition[0]).join('\n            ')}")
    }
    println("${cases.size() - failed.size()} of ${cases.size()} cases as expected")
    if (failed)
        error("wrong message for: ${failed.keySet().join('; ')}")
}
