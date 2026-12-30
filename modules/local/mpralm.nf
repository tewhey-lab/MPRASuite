// Activity and allelic skew of one cell type with mpralm
process MPRALM {
    tag "${id} ${cell}"
    label 'process_single'
    // Not part of the MPRASuite image
    conda 'bioconda::bioconductor-mpra=1.32.0'
    container 'quay.io/biocontainers/bioconductor-mpra:1.32.0--r45hdfd78af_0'

    input:
    tuple val(id), val(cell), path(samples), path(sums), path(oligos), path(variants)
    val options

    output:
    tuple val(id), path("${id}_${cell}.mpralm.*.tsv"), emit: tables
    path 'versions.yml', topic: 'versions'

    script:
    """
    mpralm.R ${options} ${task.ext.args ?: ''} \\
        --samples ${samples} \\
        --sums ${sums} \\
        --oligos ${oligos} \\
        --variants ${variants} \\
        --prefix ${id}_${cell}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mpra: \$(mpralm.R --version)
    END_VERSIONS
    """

    stub:
    """
    touch ${id}_${cell}.mpralm.activity.tsv ${id}_${cell}.mpralm.skew.tsv
    echo '"${task.process}": {mpra: stub}' > versions.yml
    """
}
