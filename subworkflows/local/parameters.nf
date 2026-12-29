// Pipeline parameters. nextflow_schema.json says what each one is; nothing about a parameter is repeated here.

def readSchema() {
    return new groovy.json.JsonSlurper().parse(file("${moduleDir}/../../nextflow_schema.json"))
}

// Parameter name -> definition, in the order of the schema
def parameterDefinitions() {
    return readSchema()['$defs'].values().inject([:]) { all, group -> all + group.properties }
}

// Converts the parameters to the types declared in the schema. Nextflow passes command line values as text, so that
// `--paired false` would otherwise count as true. Stops with a list of everything that is wrong.
def checkParameters(given, command_line) {
    def definitions = parameterDefinitions()
    def problems = unknownParameters(given.keySet() - definitions.keySet(), definitions.keySet(), command_line)
    def values = definitions.collectEntries { name, definition ->
        // a parameter file can hold lists, for example `exclude: [HepG2, K562]`
        def value = given[name] instanceof List ? given[name].join(',') : given[name]?.toString()
        if (value != null && !value.trim() && definition.default == null)
            value = null
        def problem = value == null ? null : valueProblem(value, definition)
        if (!value?.trim() && definition.default != null)
            problem = 'is empty; leave it out to get the default'
        if (problem)
            problems << "--${name} ${problem}"
        return [name, problem || value == null ? null : convertValue(value, definition.type)]
    }
    stopOn(problems + contradictions(values))
    return values
}

// Options that exclude each other. The commands refuse them too, but the model only runs at the end.
// tests/nextflow/data/contradictions.json makes sure that both have the same rules.
def contradictions(values) {
    def paired_presets = ['v2', 'encode-2022-12', 'ENCSR274WZF', 'ENCSR811QES', 'ENCSR888DPV', 'ENCSR856SQG', 'ENCSR587IBO']
    def presets_with_paired_design = ['encode-2022-09', 'ENCSR753ZRI', 'ENCSR645XWQ', 'ENCSR410EJE', 'ENCSR222QJT', 'ENCSR505LQA',
        'ENCSR554UKK', 'ENCSR443ZPY', 'ENCSR386XIB', 'ENCSR833BYO', 'ENCSR873QHK', 'ENCSR579QGV',
        'ENCSR971PLA']

    def problems = []
    if (!values.preset)
        return problems
    def old_method = values.legacy_method != null ? values.legacy_method : values.preset != 'v2'
    def paired = values.paired != null ? values.paired : values.preset in paired_presets
    if (values.reproduce_errors && values.preset == 'v2')
        problems << '--reproduce_errors needs the --preset of an earlier release, for example ENCSR274WZF'
    else if (values.reproduce_errors && !old_method)
        problems << '--reproduce_errors contradicts --legacy_method false: the errors belong to the method of that release'
    if (paired && values.glm_design && values.glm_design != 'paired')
        problems << "--glm_design ${values.glm_design} is for the unpaired model; add --paired false"
    if (values.paired == false && values.glm_design == 'paired')
        problems << '--paired false contradicts --glm_design paired; add --glm_design interaction or nested'
    if (values.paired == false && !values.glm_design && values.preset in presets_with_paired_design)
        problems << '--paired false contradicts the design of this preset, which is paired; add --glm_design interaction or nested'
    if (values.normalization_offsets && values.method && !(values.method in ['ss', 'ssn']))
        problems << "--normalization_offsets replaces the summit shift, which --method ${values.method} does not use"
    if (values.min_oligo != null && values.max_oligo != null && values.min_oligo > values.max_oligo)
        problems << "--min_oligo (${values.min_oligo}) must not exceed --max_oligo (${values.max_oligo})"
    return problems
}

// Ends the run before any task starts
def stopOn(problems) {
    if (problems)
        error("Please correct the following:\n" + problems.collect { problem -> "  - ${problem}" }.join('\n'))
}

def unknownParameters(names, known, command_line) {
    def problems = []
    names.each { name ->
        // Nextflow turns --max-error into maxError
        def snake = name.replaceAll(/([a-z0-9])([A-Z])/, '$1_$2').replace('-', '_').toLowerCase()
        def spellings = [name, snake.replace('_', '-')].unique()
        def on_command_line = spellings.any { spelling -> command_line.tokenize(' =').contains("--${spelling}".toString()) }
        if (snake in known)
            problems << "--${spellings.last()} is not a parameter; parameters are written with underscores: --${snake}"
        else if (on_command_line)
            problems << "--${name} is not a parameter of this pipeline; --help lists them"
        else if (known.any { other -> differences(name, other) <= 2 })
            problems << "${name}, set in a configuration or parameter file, is not a parameter; " +
                "did you mean ${known.min { other -> differences(name, other) }}?"
        else
            log.warn("${name}, set in a configuration or parameter file, is not a parameter of this pipeline and is ignored")
    }
    return problems
}

// Number of characters to change, insert or remove to turn one name into the other
def differences(a, b) {
    def row = (0..b.length()).toList()
    a.toList().eachWithIndex { x, i ->
        def next = [i + 1]
        b.toList().eachWithIndex { y, j ->
            next << [row[j + 1] + 1, next[j] + 1, row[j] + (x == y ? 0 : 1)].min()
        }
        row = next
    }
    return row.last()
}

// What is wrong with a value, or null
def valueProblem(text, definition) {
    def allowed = definition['enum']
    if (definition.type == 'boolean')
        return text in ['true', 'false'] ? null : "must be true or false, not '${text}'"
    if (text == 'true')
        return 'needs a value'
    if (definition.type == 'integer' && !(text ==~ /-?\d+/))
        return "must be a whole number, not '${text}'"
    if (definition.type == 'number' && !text.isBigDecimal())
        return "must be a number, not '${text}'"
    if (allowed && !(text in allowed*.toString()))
        return "must be one of ${allowed.join(', ')}; not '${text}'"
    if (definition.pattern && !(text ==~ definition.pattern))
        return "${definition.errorMessage}, not '${text}'"
    if (definition.minimum != null && text.toBigDecimal() < definition.minimum)
        return "must be at least ${definition.minimum}, not ${text}"
    if (definition.exclusiveMinimum != null && text.toBigDecimal() <= definition.exclusiveMinimum)
        return "must be greater than ${definition.exclusiveMinimum}, not ${text}"
    if (definition.maximum != null && text.toBigDecimal() > definition.maximum)
        return "must be at most ${definition.maximum}, not ${text}"
    return null
}

def convertValue(text, type) {
    if (type == 'boolean')
        return text.toBoolean()
    if (type == 'integer')
        return text.toInteger()
    if (type == 'number')
        return text.toBigDecimal()
    return text
}

// Options of one mprasuite command: the preset, then only what the user set, so that the preset decides the rest
def commandOptions(command, values) {
    def used = parameterDefinitions().findAll { name, definition -> definition.commands?.get(command) && values[name] != null }
    def options = used.collect { name, definition ->
        def option = definition.commands[command]
        if (definition.type == 'boolean')
            return option[values[name] ? 0 : 1]
        return "${option} ${shellQuote(values[name] instanceof BigDecimal ? values[name].toPlainString() : values[name].toString())}"
    }
    return (["--preset ${values.preset}"] + options.findAll()).join(' ')
}

def shellQuote(text) {
    return text ==~ /[A-Za-z0-9_.,:=+-]+/ ? text : "'" + text.replace("'", "'\\''") + "'"
}

def helpText() {
    def groups = readSchema()['$defs'].values().collect { group ->
        def lines = group.properties.collect { name, definition ->
            def choices = definition['enum'] ? " [${definition['enum'].join('|')}]" : ''
            def preset = definition.default == null ? '' : " (default: ${definition.default})"
            return "  --${name.padRight(26)}${definition.description}${choices}${preset}"
        }
        return "${group.title}\n${lines.join('\n')}"
    }
    return "Usage: nextflow run main.nf -profile <profile> --input samplesheet.csv --reference oligos.fa --attributes attributes.tsv\n\n" +
        groups.join('\n\n') + "\n\nExamples and file formats: docs/USAGE.md"
}
