// mpralm and MPRAnalyze on the counts that the model used, and the results side by side

include { EXPORT_COUNTS } from '../../modules/local/export_counts'
include { MPRALM } from '../../modules/local/mpralm'
include { MPRANALYZE } from '../../modules/local/mpranalyze'
include { COMPARE_METHODS } from '../../modules/local/compare_methods'

workflow OTHER_METHODS {
    take:
    counts      // [library, count tables, condition, attributes]
    summary     // [library, model.json]
    results     // [library, tables of the model]
    methods     // those of mpralm and mpranalyze that are wanted
    options     // of `mprasuite export`, mpralm.R and mpranalyze.R, by their names

    main:
    EXPORT_COUNTS(counts.join(summary), options.export)
    names = EXPORT_COUNTS.out.names
    cells = EXPORT_COUNTS.out.cells
        .flatMap { id, samples, sums, pools -> byCellType(id, samples, sums, pools) }
        .combine(names, by: 0)
    MPRALM(
        cells
            .filter { 'mpralm' in methods }
            .map { id, cell, samples, sums, _pools, oligos, variants -> [id, cell, samples, sums, oligos, variants] },
        options.mpralm
    )
    MPRANALYZE(cells.filter { 'mpranalyze' in methods }, options.mpranalyze)

    // A library is complete when every method is done with every cell type, or at the end with what there is
    expected = EXPORT_COUNTS.out.cells.map { id, samples, _sums, _pools -> [id, [samples].flatten().size() * methods.size()] }
    tables = MPRALM.out.tables
        .mix(MPRANALYZE.out.tables)
        .combine(expected, by: 0)
        .map { id, files, number -> [groupKey(id, number), files] }
        .groupTuple(remainder: true)
        .map { id, files -> [id.toString(), files.flatten().sort(false) { f -> f.name }] }
    COMPARE_METHODS(results.join(summary).join(names).join(tables))

    emit:
    summary = COMPARE_METHODS.out.summary
}

// [library, cell type, samples, sums, pools or []] from the files <library>_<cell type>.<content> of all cell types
def byCellType(id, samples, sums, pools) {
    return [samples].flatten().collect { table ->
        def stem = table.name.replaceFirst(/\.samples\.tsv$/, '')
        return [id, stem.substring(id.length() + 1), table, named(sums, "${stem}.sums.tsv.gz"), named(pools, "${stem}.pools.tsv.gz")]
    }
}

def named(files, name) {
    return [files].flatten().find { file -> file.name == name.toString() } ?: []
}
