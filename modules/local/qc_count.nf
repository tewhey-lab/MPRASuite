// Figures and summary numbers of the count tables
process QC_COUNT {
    tag "${id}"
    label 'process_single'

    input:
    tuple val(id), path(json), path(oligo_counts), path(oligo_barcodes)
    val options

    output:
    tuple val(id), path('qc/*'), emit: qc
    path 'versions.yml', topic: 'versions'

    script:
    """
    mprasuite qc-count ${options} ${task.ext.args ?: ''} \\
        --threads ${task.cpus} \\
        --id ${id} \\
        --count-dir . \\
        --outdir qc

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mprasuite: \$(mprasuite --version | sed 's/.* //')
    END_VERSIONS
    """

    stub:
    """
    mkdir qc
    touch qc/${id}.count_qc.json
    echo '"${task.process}": {mprasuite: stub}' > versions.yml
    """
}
