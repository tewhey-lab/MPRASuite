// One HTML page per library from the summaries of the steps that ran
process REPORT {
    tag "${id}"
    label 'process_single'

    input:
    tuple val(id), path(summaries, stageAs: 'summaries/*')

    output:
    tuple val(id), path("${id}.report.html"), emit: html
    path 'versions.yml', topic: 'versions'

    script:
    """
    mprasuite report ${task.ext.args ?: ''} \\
        --id ${id} \\
        --inputs summaries \\
        --outdir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mprasuite: \$(mprasuite --version | sed 's/.* //')
    END_VERSIONS
    """

    stub:
    """
    touch ${id}.report.html
    echo '"${task.process}": {mprasuite: stub}' > versions.yml
    """
}
