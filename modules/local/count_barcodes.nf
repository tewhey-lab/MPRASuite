// Counts the barcodes of one replicate, over all its lanes
process COUNT_BARCODES {
    tag "${id}:${replicate}"
    label 'process_low'

    input:
    tuple val(id), val(replicate), path(fastqs, stageAs: 'lane??/*', arity: '1..*')
    val options

    output:
    tuple val(id), val(replicate), path("${replicate}.barcodes.tsv.gz"), path("${replicate}.barcodes.json"), emit: barcodes
    path 'versions.yml', topic: 'versions'

    script:
    """
    mprasuite count-barcodes ${options} ${task.ext.args ?: ''} \\
        --threads ${task.cpus} \\
        --sample ${replicate} \\
        --fastq ${fastqs.join(',')} \\
        --outdir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mprasuite: \$(mprasuite --version | sed 's/.* //')
    END_VERSIONS
    """

    stub:
    """
    echo | gzip > ${replicate}.barcodes.tsv.gz
    touch ${replicate}.barcodes.json
    echo '"${task.process}": {mprasuite: stub}' > versions.yml
    """
}
