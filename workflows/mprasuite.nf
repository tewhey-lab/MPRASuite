include { MATCH } from '../modules/local/match'
include { PRESEQ } from '../modules/local/preseq'
include { QC_MATCH } from '../modules/local/qc_match'
include { COUNT_BARCODES } from '../modules/local/count_barcodes'
include { COUNT_COMPILE } from '../modules/local/count_compile'
include { QC_COUNT } from '../modules/local/qc_count'
include { MODEL } from '../modules/local/model'
include { BARCODE_MODEL } from '../modules/local/barcode_model'
include { REPORT } from '../modules/local/report'
include { OTHER_METHODS } from '../subworkflows/local/other_methods'

workflow MPRASUITE {
    take:
    plan        // list of libraries, as returned by planLibraries
    options     // mprasuite command -> its options
    preseq      // true to run preseq
    methods     // those of mpralm and mpranalyze that are to analyse the counts besides the model
    barcode_model  // true to also run the barcode model, which is CPU-hours a dataset

    main:
    libraries = channel.fromList(plan)

    // ---- match: FASTQ -> dictionary
    matched = libraries.filter { library -> 'match' in library.steps }
    MATCH(
        matched.map { library -> [library.id, library.reads1, library.reads2, library.reference, library.satmut_attributes ?: []] },
        options.match,
    )
    PRESEQ(MATCH.out.hist.filter { preseq })
    curves = preseq ? PRESEQ.out.curve : MATCH.out.hist.map { id, _hist -> [id, []] }
    QC_MATCH(
        MATCH.out.json.join(MATCH.out.plothist).join(MATCH.out.hist).join(MATCH.out.oligos).join(curves)
            .join(matched.map { library -> [library.id, library.attributes ?: []] })
    )

    // ---- count: FASTQ + dictionary -> count tables
    counted = libraries.filter { library -> 'count' in library.steps }
    COUNT_BARCODES(
        counted.flatMap { library -> library.replicates.collect { replicate -> [library.id, replicate.name, replicate.fastqs] } },
        options['count-barcodes'],
    )
    // Every library's dictionary, whether it is being counted or only modelled: COUNT_COMPILE joins on its own
    // libraries and ignores the rest, and BARCODE_MODEL wants the dictionary of a library that starts at --counts too
    dictionaries = MATCH.out.dictionary.mix(
        libraries.filter { library -> library.dictionary && !('match' in library.steps) }
            .map { library -> [library.id, library.dictionary] }
    )
    // groupKey tells groupTuple how many replicates a library has, so that it goes on as soon as its own are done
    barcodes = COUNT_BARCODES.out.barcodes
        .combine(counted.map { library -> [library.id, library.replicates.size()] }, by: 0)
        .map { id, _replicate, table, _summary, replicates -> [groupKey(id, replicates), table] }
        .groupTuple()
        .map { id, files -> [id.toString(), files.flatten().sort(false) { f -> f.name }] }
    COUNT_COMPILE(
        dictionaries
            .join(counted.map { library -> [library.id, library.replicates.collect { replicate -> [replicate.name, replicate.celltype, replicate.material] }] })
            .join(barcodes),
        options['count-compile'],
    )
    QC_COUNT(COUNT_COMPILE.out.json.join(COUNT_COMPILE.out.oligo_counts).join(COUNT_COMPILE.out.oligo_barcodes), options['qc-count'])

    // ---- model: counts -> activity and allelic skew
    modelled = libraries.filter { library -> 'model' in library.steps }
    // By barcode, although the model sums them up: it also says how much each result depends on single barcodes
    tables = COUNT_COMPILE.out.barcode_counts.join(COUNT_COMPILE.out.condition).mix(
        modelled.filter { library -> library.counts }.map { library -> [library.id, library.counts, library.condition] }
    )
    model_inputs = tables.join(modelled.map { library -> [library.id, library.attributes] })
    MODEL(model_inputs, options.model)
    // The dictionary gives each barcode its class; a library counted from a ready-made table has none,
    // and then the model puts every barcode in one class and says so.
    if (barcode_model) {
        BARCODE_MODEL(
            model_inputs.join(dictionaries, remainder: true)
                .filter { entry -> entry[1] }
                .map { id, counts, condition, attributes, dictionary -> [id, counts, condition, attributes, dictionary ?: []] },
            options['barcode-model'],
        )
    }
    comparison = channel.empty()
    if (methods) {
        OTHER_METHODS(model_inputs, MODEL.out.json, MODEL.out.results, methods, options)
        comparison = OTHER_METHODS.out.summary
    }

    // ---- report, as soon as a library is done, or of what there is at the end
    model_report = MODEL.out.json
        .join(MODEL.out.plots)
        .map { id, json, plots -> [id, ([json] + [plots]).flatten()] }
    REPORT(
        MATCH.out.json.mix(QC_MATCH.out.qc, COUNT_COMPILE.out.json, QC_COUNT.out.qc, model_report, comparison)
            .combine(libraries.map { library -> [library.id, library.steps.sum { step -> step == 'model' && !methods ? 1 : 2 }] }, by: 0)
            .map { id, files, parts -> [groupKey(id, parts), files] }
            .groupTuple(remainder: true)
            .map { id, files -> [id.toString(), files.flatten().sort(false) { f -> f.name }] }
    )

    emit:
    dictionary = MATCH.out.dictionary
    counts = COUNT_COMPILE.out.barcode_counts
    results = MODEL.out.results
    report = REPORT.out.html
}
