// The counts in the form that mpralm and MPRAnalyze need: the same oligos, variants and size factors as in the model
process EXPORT_COUNTS {
    tag "${id}"
    label 'process_medium'

    input:
    tuple val(id), path(counts, stageAs: 'counts/??/*'), path(condition, stageAs: 'condition/*'), path(attributes, stageAs: 'attributes/*'), path(summary, stageAs: 'summary/*')
    val options

    output:
    tuple val(id), path("${id}.oligos.tsv.gz"), path("${id}.variants.tsv.gz"), emit: names
    tuple val(id), path("${id}_*.samples.tsv"), path("${id}_*.sums.tsv.gz"), path("${id}_*.pools.tsv.gz", arity: '0..*'), emit: cells
    path 'versions.yml', topic: 'versions'

    script:
    """
    mprasuite export ${options} ${task.ext.args ?: ''} \\
        --id ${id} \\
        --counts "${[counts].flatten().join(',')}" \\
        --condition "${condition}" \\
        --attributes "${attributes}" \\
        --model-summary "${summary}" \\
        --outdir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mprasuite: \$(mprasuite --version | sed 's/.* //')
    END_VERSIONS
    """

    stub:
    """
    touch ${id}.oligos.tsv.gz ${id}.variants.tsv.gz ${id}_CELL.samples.tsv ${id}_CELL.sums.tsv.gz ${id}_CELL.pools.tsv.gz
    echo '"${task.process}": {mprasuite: stub}' > versions.yml
    """
}
