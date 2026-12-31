// Activity and allelic skew from a likelihood for every single barcode.
// Hours of CPU where MODEL takes seconds, so it has a label of its own; it is off unless --barcode_model.
process BARCODE_MODEL {
    tag "${id}"
    label 'process_barcode_model'

    input:
    tuple val(id), path(counts, stageAs: 'counts/??/*'), path(condition, stageAs: 'condition/*'), path(attributes, stageAs: 'attributes/*'), path(dictionary, stageAs: 'dictionary/*')
    val options

    output:
    tuple val(id), path('results/*'), emit: results
    tuple val(id), path("${id}.barcode_model.json"), emit: json
    path 'versions.yml', topic: 'versions'

    script:
    def with_dictionary = dictionary ? "--dictionary ${dictionary}" : ''
    // The fit cache lives in this task's own directory and nowhere else, so a run never inherits one from
    // a run before it: the plasmid fit is shared across the cell types of this library, within this task,
    // and thrown away with the directory. The `rm` is for a retry that lands in a directory already used.
    """
    rm -rf fits

    mprasuite barcode-model ${options} ${task.ext.args ?: ''} \\
        --threads ${task.cpus} \\
        --id ${id} \\
        --counts "${[counts].flatten().join(',')}" \\
        --condition "${condition}" \\
        --attributes "${attributes}" \\
        ${with_dictionary} \\
        --fit-cache fits \\
        --outdir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mprasuite: \$(mprasuite --version | sed 's/.* //')
        numba: \$(python -c 'import numba; print(numba.__version__)')
    END_VERSIONS
    """

    stub:
    """
    mkdir results
    touch results/${id}_CELL_emVAR_barcode_00000000.out results/${id}_CELL_activity_barcode_00000000.out
    touch ${id}.barcode_model.json
    echo '"${task.process}": {mprasuite: stub, numba: stub}' > versions.yml
    """
}
