// Figures and summary numbers of the barcode-oligo dictionary
process QC_MATCH {
    tag "${id}"
    label 'process_single'

    input:
    // attributes, if there are any, say which oligos are the two alleles of a variant
    tuple val(id), path(json), path(plothist), path(hist), path(oligos), path(preseq, stageAs: 'preseq/*'), path(attributes, stageAs: 'attributes/*')

    output:
    tuple val(id), path('qc/*'), emit: qc
    path 'versions.yml', topic: 'versions'

    script:
    def curve = preseq ? "--preseq \"${preseq}\"" : ''
    def alleles = attributes ? "--attributes \"${attributes}\"" : ''
    """
    mprasuite qc-match ${curve} ${alleles} ${task.ext.args ?: ''} \\
        --id ${id} \\
        --match-dir . \\
        --outdir qc

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mprasuite: \$(mprasuite --version | sed 's/.* //')
    END_VERSIONS
    """

    stub:
    """
    mkdir qc
    touch qc/${id}.match_qc.json
    echo '"${task.process}": {mprasuite: stub}' > versions.yml
    """
}
