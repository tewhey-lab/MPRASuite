// MPRAmodel, mpralm and MPRAnalyze side by side
process COMPARE_METHODS {
    tag "${id}"
    label 'process_single'

    input:
    tuple val(id), path(results, stageAs: 'model/*'), path(summary), path(oligos), path(variants), path(tables, stageAs: 'others/*')

    output:
    tuple val(id), path("${id}_*_methods.tsv"), emit: tables
    tuple val(id), path("${id}.methods.{json,png}"), emit: summary
    tuple val(id), path("${id}.methods.pdf"), emit: figure
    path 'versions.yml', topic: 'versions'

    script:
    """
    mprasuite compare-methods ${task.ext.args ?: ''} \\
        --model-summary ${summary} \\
        --model-results model \\
        --others others \\
        --oligos ${oligos} \\
        --variants ${variants} \\
        --outdir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mprasuite: \$(mprasuite --version | sed 's/.* //')
    END_VERSIONS
    """

    stub:
    """
    touch ${id}_CELL_activity_methods.tsv ${id}.methods.json ${id}.methods.png ${id}.methods.pdf
    echo '"${task.process}": {mprasuite: stub}' > versions.yml
    """
}
