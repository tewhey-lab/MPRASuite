// What a run prints and saves about itself

// Prints what will run for each library, and what will not
def announce(plan, values) {
    def lines = plan.collect { library ->
        def sizes = [
            match: "${library.reads1.size()} lanes",
            count: "${library.replicates.size()} replicates",
            model: library.counts ? [library.counts].flatten()*.name.join(', ') : 'counts of this run',
        ]
        def steps = library.steps.collect { step -> "${step} (${sizes[step]})" }.join(', ')
        def skipped = library.skipped.collect { step, reasons -> "\n      no ${step}: ${reasons.join('; ')}" }.join('')
        return "  ${library.id}: ${steps}${skipped}"
    }
    log.info("MPRASuite ${workflow.manifest.version}, preset ${values.preset}, results in ${values.outdir}\n${lines.join('\n')}")
}

// Saves the command, the parameters and the input files behind the results in pipeline_info/run_<time>.json
def recordRun(plan, values, options) {
    def record = [
        started: workflow.start.toString(),
        command: workflow.commandLine,
        profile: workflow.profile,
        pipeline: [version: workflow.manifest.version, repository: workflow.repository, commit: workflow.commitId],
        nextflow: workflow.nextflow.version.toString(),
        session: workflow.sessionId.toString(),
        parameters: values.findAll { _name, value -> value != null },
        mprasuite_options: options,
        libraries: plan,
    ]
    def target = file("${values.outdir}/pipeline_info/run_${workflow.start.format(java.time.format.DateTimeFormatter.ofPattern('yyyyMMdd_HHmmss'))}.json")
    target.parent.mkdirs()
    target.text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(filesAsText(record))) + '\n'
}

def filesAsText(value) {
    if (value instanceof Map)
        return value.collectEntries { key, inner -> [key, filesAsText(inner)] }
    if (value instanceof Path)
        return value.toUriString()
    if (value instanceof Collection)
        return value.collect { inner -> filesAsText(inner) }
    return value
}
