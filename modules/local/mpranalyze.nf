// Activity and allelic skew of one cell type with MPRAnalyze
process MPRANALYZE {
    tag "${id} ${cell}"
    label 'process_high'
    // Not part of the MPRASuite image
    conda 'bioconda::bioconductor-mpranalyze=1.28.0'
    container 'quay.io/biocontainers/bioconductor-mpranalyze:1.28.0--r45hdfd78af_0'

    input:
    tuple val(id), val(cell), path(samples), path(sums), path(pools), path(oligos), path(variants)
    val options

    output:
    tuple val(id), path("${id}_${cell}.mpranalyze.*.tsv"), emit: tables
    path 'versions.yml', topic: 'versions'

    script:
    """
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1  # the fits already run in parallel

    mpranalyze.R ${options} ${task.ext.args ?: ''} \\
        --threads ${task.cpus} \\
        --samples ${samples} \\
        --sums ${sums} \\
        --pools ${pools} \\
        --oligos ${oligos} \\
        --variants ${variants} \\
        --prefix ${id}_${cell}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        MPRAnalyze: \$(mpranalyze.R --version)
    END_VERSIONS
    """

    stub:
    """
    touch ${id}_${cell}.mpranalyze.activity.tsv ${id}_${cell}.mpranalyze.skew.tsv
    echo '"${task.process}": {MPRAnalyze: stub}' > versions.yml
    """
}
