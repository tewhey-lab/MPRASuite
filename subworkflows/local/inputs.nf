// Reads the sample tables and decides, for each library, which steps run on which files. Everything that can be wrong
// with the inputs is reported here, before any task starts.

include { stopOn } from './parameters'

// Returns one map per library:
//   id                  prefix of every result file
//   steps               those of match, count and model that will run
//   skipped             step -> why it will not run, when the user did not ask for particular steps
//   reads1, reads2      barcode-oligo sequencing, one FASTQ per lane, mates at the same index
//   replicates          [name, celltype, material, fastqs] in table order, which becomes the column order of the counts
//   reference, satmut_attributes, dictionary, attributes, counts, condition      files, or null
def planLibraries(values) {
    def problems = []
    def rows = readSamples(values, problems)
    def files = readLibraryFiles(values, rows*.library.unique(false), problems)
    stopOn(problems)

    def libraries = files.collect { id, paths ->
        def mine = rows.findAll { row -> row.library == id }
        def match_rows = mine.findAll { row -> row.step == 'match' }
        def library = [
            id: id,
            reads1: match_rows*.fastq_1,
            reads2: match_rows*.fastq_2,
            replicates: groupReplicates(id, mine.findAll { row -> row.step == 'count' }, problems),
        ] + paths
        checkLanes(library, problems)
        if (library.condition && library.counts)
            checkCondition(library, problems)
        else if (library.condition)
            problems << "library ${id}: --condition describes the columns of --counts, which is not given"
        return library
    }
    stopOn(problems)

    def requested = values.step ? values.step.tokenize(',') : null
    def planned = libraries.collect { library -> library + chooseSteps(library, requested, problems) }
    def by_barcode = [mpranalyze: values.mpranalyze, barcode_model: values.barcode_model].findAll { _name, on -> on }
    if (by_barcode)
        planned.findAll { library -> 'model' in library.steps }.each { library -> checkBarcodes(library, by_barcode.keySet(), problems) }
    stopOn(problems)
    return planned
}

// ---- sample tables ------------------------------------------------------------------------------------------------

// Rows [library, step, replicate, celltype, material, fastq_1, fastq_2] of the samplesheet or of the legacy lists
def readSamples(values, problems) {
    if (values.input && (values.match_acc_id || values.count_acc_id)) {
        problems << 'give either --input or --match_acc_id/--count_acc_id, not both'
        return []
    }
    def rows = []
    if (values.input)
        rows += readSamplesheet(values.input, problems)
    if (values.match_acc_id)
        rows += readMatchList(values.match_acc_id, problems)
    def ids = rows*.library.unique(false)
    if (values.library && ids && !(values.library in ids))
        problems << "--library ${values.library} is not in ${values.input ?: values.match_acc_id}, which lists ${ids.join(', ')}"
    if (values.count_acc_id && !values.library && ids.size() != 1)
        problems << '--count_acc_id does not say which library it belongs to: add --library'
    else if (values.count_acc_id)
        rows += readCountList(values.count_acc_id, values.library ?: ids[0], problems)
    return rows
}

def readSamplesheet(name, problems) {
    def sheet = existingFile(name, null, '--input', problems)
    if (!sheet)
        return []
    return readCsv(sheet, ['library', 'step', 'fastq_1'], ['fastq_2', 'replicate', 'celltype', 'material'], problems).collect { row ->
        def wanted = [match: ['fastq_1', 'fastq_2'], count: ['fastq_1', 'replicate', 'celltype', 'material']][row.step]
        if (!wanted)
            problems << "${row.where}: step must be match or count, not '${row.step ?: ''}'"
        (wanted ?: []).findAll { column -> !row[column] }.each { column ->
            problems << "${row.where}: ${column} is empty; a ${row.step} row needs it"
        }
        ['fastq_2', 'replicate', 'celltype', 'material'].findAll { column -> wanted && !(column in wanted) && row[column] }.each { column ->
            problems << "${row.where}: ${column} must be empty in a ${row.step} row"
        }
        return checkSample(row, sheet.parent, problems)
    }
}

// Legacy MPRAmatch list: FASTQ path and <library>_r1 or <library>_r2. The n-th r1 file of a library is the mate of its
// n-th r2 file.
def readMatchList(name, problems) {
    def entries = readLegacyList(name, '--match_acc_id', ['FASTQ path', '<library>_r1 or <library>_r2'], problems).collect { row ->
        def named = (row.columns[1] =~ /^(.+)_r([12])$/).findAll()
        if (!named)
            problems << "${row.where}: the second column must end in _r1 or _r2, not '${row.columns[1]}'"
        return named ? row + [library: named[0][1], read: named[0][2]] : null
    }
    return entries.findAll().groupBy { entry -> entry.library }.collectMany { id, files ->
        def reads1 = files.findAll { entry -> entry.read == '1' }
        def reads2 = files.findAll { entry -> entry.read == '2' }
        if (reads1.size() != reads2.size())
            problems << "${file(name).name}: library ${id} has ${reads1.size()} read 1 but ${reads2.size()} read 2 files"
        return [reads1, reads2].transpose().collect { read1, read2 ->
            checkSample([where: read1.where, where_2: read2.where, library: id, step: 'match', fastq_1: read1.columns[0], fastq_2: read2.columns[0]], file(name).parent, problems)
        }
    }
}

// Legacy MPRAcount list: FASTQ path, replicate, cell type, DNA or RNA
def readCountList(name, id, problems) {
    return readLegacyList(name, '--count_acc_id', ['FASTQ path', 'replicate', 'cell type', 'DNA or RNA'], problems).collect { row ->
        def (fastq, replicate, celltype, material) = row.columns
        checkSample([where: row.where, library: id, step: 'count', replicate: replicate, celltype: celltype, material: material, fastq_1: fastq], file(name).parent, problems)
    }
}

// The old scripts let the shell read these lists, which also expanded patterns such as S1_L00[1-2]_R1_001.fastq.gz
def readLegacyList(name, option, columns, problems) {
    def list = existingFile(name, null, option, problems)
    return (list ? readColumns(list, columns, problems) : []).collectMany { row ->
        def fastq = row.columns[0]
        def matches = fastq =~ /[*?\[]/ ? files(absoluteName(fastq, list.parent))*.toString().sort() : []
        return (matches ?: [fastq]).collect { match -> row + [columns: [match] + row.columns.drop(1)] }
    }
}

// Libraries, replicates and cell types are parts of file names and of command lines
def isName(text) {
    return text ==~ /[A-Za-z0-9][A-Za-z0-9._-]*/
}

// One row of either format, with its FASTQ names turned into files. Relative names start at the table's own directory.
def checkSample(row, directory, problems) {
    ['library', 'replicate', 'celltype'].findAll { column -> row[column] && !isName(row[column]) }.each { column ->
        problems << "${row.where}: ${column} '${row[column]}' may contain only letters, digits, dot, underscore and hyphen"
    }
    if (row.material && !(row.material in ['DNA', 'RNA']))
        problems << "${row.where}: material must be DNA or RNA, not '${row.material}'"
    if (row.celltype == 'DNA' && row.material == 'RNA')
        problems << "${row.where}: cell type DNA is the plasmid or genomic reference and cannot have material RNA"
    def fastqs = ['fastq_1', 'fastq_2'].collectEntries { column ->
        def where = (column == 'fastq_2' && row.where_2) ? row.where_2 : row.where
        def fastq = row[column] ? existingFile(row[column], directory, where, problems) : null
        // File names are passed to mprasuite in comma-separated lists
        if (fastq && !(fastq.name ==~ /[A-Za-z0-9._+=@:~%#-]+/))
            problems << "${where}: '${fastq.name}' contains a space, comma or other special character; rename or link the file"
        return [column, fastq]
    }
    return row + fastqs
}

// Lanes of a replicate stay together, in table order. Lanes of different replicates are never merged.
def groupReplicates(id, rows, problems) {
    return rows.groupBy { row -> row.replicate }.collect { name, lanes ->
        def samples = lanes.collect { lane -> [lane.celltype, lane.material].join(' ') }.unique(false)
        if (samples.size() > 1)
            problems << "library ${id}: replicate ${name} is used for different samples: ${samples.join(', ')}"
        return [name: name, celltype: lanes[0].celltype, material: lanes[0].material, fastqs: lanes*.fastq_1]
    }
}

def checkLanes(library, problems) {
    ([[name: 'read 1', fastqs: library.reads1], [name: 'read 2', fastqs: library.reads2]] + library.replicates).each { sample ->
        sample.fastqs.countBy { fastq -> fastq }.findAll { _fastq, times -> times > 1 }.each { fastq, times ->
            problems << "library ${library.id}: ${fastq} is listed ${times} times for ${sample.name}, so its reads would be counted ${times} times"
        }
    }
    // The usual names show which lane a file belongs to: S1_L001_R1_001.fastq.gz and S1_L001_R2_001.fastq.gz
    [library.reads1, library.reads2].transpose().each { read1, read2 ->
        def mate = read1.name.replaceFirst(/_R1([_.])/, '_R2$1')
        if (read1 == read2)
            problems << "library ${library.id}: ${read1} is given as both read 1 and read 2"
        else if (mate != read1.name && read2.name != mate && mate in library.reads2*.name)
            problems << "library ${library.id}: ${read1.name} is paired with ${read2.name}; list read 1 and read 2 files in the same lane order"
    }
    library.replicates.collectMany { replicate -> replicate.fastqs.collect { fastq -> [fastq, replicate.name] } }
        .groupBy { fastq, _name -> fastq }.findAll { _fastq, uses -> uses*.get(1).unique(false).size() > 1 }.each { fastq, uses ->
            log.warn("library ${library.id}: ${fastq.name} is counted for ${uses*.get(1).join(' and ')}; these are not independent replicates")
        }
}

// ---- files of a library -------------------------------------------------------------------------------------------

// Library id -> its files. A file named in --libraries wins over the parameter, which applies to every library.
def readLibraryFiles(values, sample_ids, problems) {
    def kinds = ['reference', 'satmut_attributes', 'dictionary', 'attributes', 'counts', 'condition']
    def table = values.libraries ? existingFile(values.libraries, null, '--libraries', problems) : null
    def rows = table ? readCsv(table, ['library'], kinds, problems) : []
    rows.countBy { row -> row.library }.findAll { _id, times -> times > 1 }.each { id, times ->
        problems << "${table.name}: library ${id} has ${times} rows; it can have one"
    }
    def ids = (sample_ids + rows*.library + [values.library]).findAll().unique()
    (rows*.library + [values.library]).findAll { id -> id && !isName(id) }.unique().each { id ->
        problems << "library '${id}' may contain only letters, digits, dot, underscore and hyphen"
    }
    if (!ids && !problems)
        problems << 'no library to work on: give --input, --libraries, --match_acc_id, --count_acc_id with --library, or --counts with --library'
    if (ids.size() > 1 && (values.counts || values.condition))
        problems << "--counts and --condition belong to one library, but there are ${ids.size()} (${ids.join(', ')}); use --libraries"

    def shared = kinds.collectEntries { kind ->
        // cell types or replicates may be in different count tables
        def names = (kind == 'counts' ? values.counts?.tokenize(',')*.trim() : [values[kind]])?.findAll() ?: []
        def found = names.collect { name -> existingFile(name, null, "--${kind}", problems) }
        return [kind, found.size() > 1 ? found : found ? found[0] : null]
    }
    return ids.collectEntries { id ->
        def row = rows.find { candidate -> candidate.library == id } ?: [:]
        def own = kinds.findAll { kind -> row[kind] }.collectEntries { kind ->
            if (kind == 'counts') {
                def names = row[kind].tokenize(',;')*.trim().findAll()
                def found = names.collect { name -> existingFile(name, table.parent, "${row.where}, ${kind}", problems) }
                return [kind, found.size() > 1 ? found : found ? found[0] : null]
            }
            return [kind, existingFile(row[kind], table.parent, "${row.where}, ${kind}", problems)]
        }
        return [id, shared + own]
    }
}

// The condition file must label the plasmid or genomic DNA replicates DNA; the model compares every cell type with them
def checkCondition(library, problems) {
    def rows = library.condition.text.replaceFirst('^\uFEFF', '').readLines().withIndex(1).findAll { line, _n -> line.trim() }.collect { line, number ->
        [where: "${library.condition.name} line ${number}", columns: line.split('\t', -1)*.trim()]
    }
    rows.findAll { row -> row.columns.size() != 2 || !row.columns.every { field -> field } }.each { row ->
        problems << "${row.where}: expected 2 tab-separated columns (replicate, cell type), found ${row.columns.size()}"
    }
    if (!rows)
        problems << "${library.condition.name} is empty"
    def celltypes = rows.findAll { row -> row.columns.size() == 2 && row.columns.every { field -> field } }*.columns*.get(1).unique()
    if (celltypes && !('DNA' in celltypes))
        problems << "library ${library.id}: ${library.condition.name} has no replicate of cell type DNA, only ${celltypes.join(', ')}; label the plasmid replicates DNA"
    celltypes.findAll { celltype -> !isName(celltype) }.each { celltype ->
        problems << "library ${library.id}: cell type '${celltype}' in ${library.condition.name} may contain only letters, digits, dot, underscore and hyphen"
    }
}

// MPRAnalyze groups the barcodes and the barcode model gives every one its own likelihood, so counts that are
// already summed by oligo are of no use to either
def checkBarcodes(library, wanted, problems) {
    def asked = wanted.collect { name -> "--${name}" }.join(' and ')
    [library.counts].flatten().findAll { table -> table && !('Barcode' in firstLine(table).tokenize('\t')) }.each { table ->
        problems << "library ${library.id}: ${asked} needs counts by barcode, but ${table.name} has no column Barcode"
    }
}

def firstLine(path) {
    return path.withInputStream { raw ->
        def stream = path.name.endsWith('.gz') ? new java.util.zip.GZIPInputStream(raw) : raw
        return stream.withReader { reader -> reader.readLine() ?: '' }
    }
}

// ---- steps --------------------------------------------------------------------------------------------------------

// Without --step, run what the inputs allow and say why the rest is skipped. With --step, run exactly that or fail.
def chooseSteps(library, requested, problems) {
    def counts = [library.counts].flatten().findAll()*.name.join(', ')
    def replacement = counts ?: library.dictionary?.name
    def reasons = [:]
    reasons.match = replacement ? ["${replacement} replaces it"] : [
        library.reads1 ? null : 'there are no FASTQ files for it',
        library.reference ? null : '--reference is missing',
    ].findAll()
    def matching = requested ? 'match' in requested : !reasons.match

    reasons.count = library.counts ? ["${counts} replaces it"] : [
        library.replicates ? null : 'there are no FASTQ files for it',
        library.dictionary || matching ? null : 'there is no dictionary: give --dictionary or run match',
    ].findAll()
    def counting = requested ? 'count' in requested : !reasons.count
    def dna = counting ? dnaReference(library) : null
    if (counting && !dna.labels)
        problems << "library ${library.id}: there is no DNA replicate to compare the RNA with"
    if (counting && dna.labels.size() > 1)
        problems << "library ${library.id}: the DNA replicates have several cell types (${dna.labels.join(', ')}). Give all of them the cell type DNA. If each belongs to other RNA replicates, make each group a library of its own"

    reasons.model = [
        library.attributes ? null : '--attributes is missing',
        library.counts && !library.condition ? '--condition is missing' : null,
        library.counts || counting ? null : 'there are no counts: give --counts and --condition, or run count',
    ].findAll()

    def steps = ['match', 'count', 'model'].findAll { step -> requested ? step in requested : !reasons[step] }
    if (requested)
        steps.each { step -> reasons[step].each { reason -> problems << "library ${library.id}: cannot run ${step}: ${reason}" } }
    else if (!steps)
        problems << "library ${library.id}: nothing to run. ${reasons.collect { step, why -> "${step}: ${why.join('; ')}" }.join('. ')}"
    return [
        steps: steps,
        skipped: requested ? [:] : reasons.findAll { _step, why -> why },
        replicates: dna ? dna.replicates : library.replicates,
    ]
}

// Cell type DNA marks the reference that RNA is compared with. Many existing lists label those replicates Plasmid and
// only say DNA in the material column; with a single such label the meaning is clear, so it is changed to DNA.
def dnaReference(library) {
    def labels = library.replicates.findAll { replicate -> replicate.material == 'DNA' }*.celltype.unique(false)
    if (labels.size() != 1 || labels == ['DNA'])
        return [labels: labels, replicates: library.replicates]
    log.info("library ${library.id}: the DNA replicates, cell type ${labels[0]}, are the DNA reference")
    return [labels: labels, replicates: library.replicates.collect { replicate ->
        replicate.material == 'DNA' ? replicate + [celltype: 'DNA'] : replicate
    }]
}

// ---- reading tables -----------------------------------------------------------------------------------------------

def splitCsvLine(line) {
    def cells = []
    def current = new StringBuilder()
    def inQuotes = false
    def prevQuote = false
    line.toList().each { c ->
        if (prevQuote) {
            prevQuote = false
            if (c == '"') {
                current.append('"')
                return
            }
            inQuotes = false
        }
        if (c == '"') {
            if (inQuotes)
                prevQuote = true
            else
                inQuotes = true
        } else if (c == ',' && !inQuotes) {
            cells << current.toString().trim()
            current.setLength(0)
        } else {
            current.append(c)
        }
    }
    cells << current.toString().trim()
    return cells
}

// Rows of a CSV file as maps, with `where` naming the file and line for messages
def readCsv(table, required, optional, problems) {
    // Spreadsheet programs add a byte order mark, carriage returns, quotes and rows of commas
    def lines = table.text.replaceFirst('^\uFEFF', '').readLines()
    def cells = lines.collect { line -> splitCsvLine(line) }
    def header = cells ? cells[0] : []
    def missing = required - header
    def unknown = header.findAll() - required - optional
    if (missing || unknown || header.findAll().countBy { column -> column }.any { _column, times -> times > 1 }) {
        problems << "${table.name}: the header must have the columns ${required.join(', ')} and may have ${optional.join(', ')}, separated by commas; it is '${lines ? lines[0] : ''}'"
        return []
    }
    def rows = cells.withIndex(1).drop(1).findAll { row, _number -> row.any() }.collect { row, number ->
        if (row.size() != header.size())
            problems << "${table.name} line ${number}: ${row.size()} columns, but the header has ${header.size()}"
        else if ([header, row].transpose().any { column, cell -> cell && !column })
            problems << "${table.name} line ${number}: a value is in a column that has no name in the header"
        return [header, row].transpose().collectEntries() + [where: "${table.name} line ${number}"]
    }
    rows.findAll { row -> !row.library }.each { row -> problems << "${row.where}: library is empty" }
    if (!rows)
        problems << "${table.name}: there are no rows below the header"
    return rows.findAll { row -> row.library }
}

// Rows of a legacy list: no header, columns separated by any white space
def readColumns(list, columns, problems) {
    def rows = list.text.replaceFirst('^\uFEFF', '').readLines().withIndex(1).findAll { line, _number -> line.trim() }.collect { line, number ->
        [where: "${list.name} line ${number}", columns: line.tokenize()]
    }
    rows.findAll { row -> row.columns.size() != columns.size() }.each { row ->
        problems << "${row.where}: expected ${columns.size()} columns (${columns.join(', ')}), found ${row.columns.size()}"
    }
    if (!rows)
        problems << "${list.name} is empty"
    return rows.findAll { row -> row.columns.size() == columns.size() }
}

// The file, or null after noting the problem
def existingFile(name, directory, where, problems) {
    def path = file(absoluteName(name, directory), glob: false)
    if (path.exists() && !path.isDirectory())
        return path
    problems << "${where}: ${path.isDirectory() ? 'is a directory, not a file' : 'no such file'}: ${path.toUriString()}"
    return null
}

// Relative names start at the directory of the table that lists them; given as a parameter, at the launch directory
def absoluteName(name, directory) {
    return directory && !name.startsWith('/') && !name.contains('://') ? "${directory}/${name}" : name
}
