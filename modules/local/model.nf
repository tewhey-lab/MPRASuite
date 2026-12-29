// Oligo activity and allelic skew of a library
process MODEL {
    tag "${id}"
    label 'process_medium'

    input:
    tuple val(id), path(counts, stageAs: 'counts/??/*'), path(condition, stageAs: 'condition/*'), path(attributes, stageAs: 'attributes/*')
    val options

    output:
    tuple val(id), path('results/*'), emit: results
    tuple val(id), path('plots/*', arity: '0..*'), emit: plots
    tuple val(id), path("${id}.model.json"), emit: json
    path 'versions.yml', topic: 'versions'

    script:
    """
    mprasuite model ${options} ${task.ext.args ?: ''} \\
        --threads ${task.cpus} \\
        --id ${id} \\
        --counts "${[counts].flatten().join(',')}" \\
        --condition "${condition}" \\
        --attributes "${attributes}" \\
        --outdir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mprasuite: \$(mprasuite --version | sed 's/.* //')
    END_VERSIONS
    """

    stub:
    """
    mkdir results plots
    touch results/${id}_CELL_00000000.out results/${id}_CELL_emVAR_glm_00000000.out plots/stub.pdf ${id}.model.json
    echo '"${task.process}": {mprasuite: stub}' > versions.yml
    """
}
