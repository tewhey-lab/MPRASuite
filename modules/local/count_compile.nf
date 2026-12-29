// Joins the barcode counts of all replicates with the dictionary into the count tables of a library
process COUNT_COMPILE {
    tag "${id}"
    label 'process_medium'

    input:
    // samples: [replicate, cell type, material] in column order
    tuple val(id), path(dictionary, stageAs: 'dictionary/*'), val(samples), path(barcodes, stageAs: 'barcodes/*')
    val options

    output:
    tuple val(id), path("${id}.count{,.gz}"), emit: barcode_counts
    tuple val(id), path("${id}_*.counts{,.gz}", arity: '0..*'), emit: celltype_counts
    tuple val(id), path("${id}.oligo_counts.tsv.gz"), emit: oligo_counts
    tuple val(id), path("${id}.oligo_barcodes.tsv.gz"), emit: oligo_barcodes
    tuple val(id), path("${id}_condition.txt"), emit: condition
    tuple val(id), path("${id}.{stats,log}", arity: '2'), emit: stats
    tuple val(id), path("${id}.count.json"), emit: json
    tuple val(id), path("*.tag{,.gz}", arity: '0..*'), emit: tags
    path 'versions.yml', topic: 'versions'

    script:
    """
    printf '%s\\t%s\\t%s\\n' replicate celltype material ${samples.flatten().join(' ')} > samples.tsv

    mprasuite count-compile ${options} ${task.ext.args ?: ''} \\
        --threads ${task.cpus} \\
        --id ${id} \\
        --dictionary "${dictionary}" \\
        --samples samples.tsv \\
        --barcodes-dir barcodes \\
        --outdir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mprasuite: \$(mprasuite --version | sed 's/.* //')
    END_VERSIONS
    """

    stub:
    """
    echo | gzip | tee ${id}.count.gz ${id}_CELL.counts.gz ${id}.oligo_counts.tsv.gz ${id}.oligo_barcodes.tsv.gz > /dev/null
    touch ${id}_condition.txt ${id}.stats ${id}.log ${id}.count.json
    echo '"${task.process}": {mprasuite: stub}' > versions.yml
    """
}
