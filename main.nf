#!/usr/bin/env nextflow

include { checkParameters ; commandOptions ; helpText ; stopOn } from './subworkflows/local/parameters'
include { planLibraries } from './subworkflows/local/inputs'
include { announce ; recordRun } from './subworkflows/local/records'
include { MPRASUITE } from './workflows/mprasuite'

workflow {
    main:
    if (params.help in [true, 'true']) {
        println(helpText())
        exit(0)
    }
    def values = checkParameters(params, workflow.commandLine)
    def plan = planLibraries(values)
    def commands = ['match', 'count-barcodes', 'count-compile', 'qc-count', 'model', 'barcode-model']
    def options = commands.collectEntries { command -> [command, commandOptions(command, values)] }
    def methods = ['mpralm', 'mpranalyze'].findAll { method -> values[method] }
    if (methods && !plan.any { library -> 'model' in library.steps })
        stopOn(["--${methods.join(' and --')} needs the results of the model, but the model does not run for any library"])
    if (values.barcode_model && !plan.any { library -> 'model' in library.steps })
        stopOn(['--barcode_model needs the counts that the model step reads, but the model does not run for any library'])
    options.export = values.mpranalyze ? "--barcodes --pools ${values.mpranalyze_pools}" : ''
    options.mpranalyze = "--replicates ${values.mpranalyze_replicates}"
    options.mpralm = "--min-dna ${values.mpralm_min_dna}"
    announce(plan, values)
    recordRun(plan, values, options)

    MPRASUITE(plan, options, values.preseq, methods, values.barcode_model)

    // toString: older versions of Nextflow cannot store the version object that the text would otherwise refer to
    def pipeline_versions = "Workflow:\n    MPRASuite: ${workflow.manifest.version}\n    Nextflow: ${workflow.nextflow.version}\n".toString()
    channel.topic('versions')
        .map { versions -> versions.text }
        .unique()
        .mix(channel.of(pipeline_versions))
        .collectFile(name: 'software_versions.yml', storeDir: "${values.outdir}/pipeline_info", sort: true)
}
