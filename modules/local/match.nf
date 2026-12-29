// Merges read pairs, finds barcode and oligo in each merged read, identifies the oligo and builds the dictionary
process MATCH {
    tag "${id}"
    label 'process_high'

    input:
    // Lanes keep their file names in numbered directories: two runs of a library often use the same names
    tuple val(id), path(reads1, stageAs: 'read1/??/*', arity: '1..*'), path(reads2, stageAs: 'read2/??/*', arity: '1..*'), path(reference, stageAs: 'reference/*'), path(satmut_attributes, stageAs: 'satmut/*')
    val options

    output:
    tuple val(id), path("${prefix}.parsed{,.gz}"), emit: dictionary
    tuple val(id), path("${prefix}.plothist"), emit: plothist
    tuple val(id), path("${prefix}.hist"), emit: hist
    tuple val(id), path("${id}.match_oligos.tsv.gz"), emit: oligos
    tuple val(id), path("${id}.match.json"), emit: json
    path 'versions.yml', topic: 'versions'

    script:
    prefix = "${id}.merged.match.enh.mapped.barcode.ct"
    def satmut = satmut_attributes ? "--attributes \"${satmut_attributes}\"" : ''
    """
    mprasuite match ${options} ${satmut} ${task.ext.args ?: ''} \\
        --threads ${task.cpus} \\
        --id ${id} \\
        --reads1 "${reads1.join(',')}" \\
        --reads2 "${reads2.join(',')}" \\
        --reference "${reference}" \\
        --outdir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mprasuite: \$(mprasuite --version | sed 's/.* //')
    END_VERSIONS
    """

    stub:
    prefix = "${id}.merged.match.enh.mapped.barcode.ct"
    """
    echo | gzip | tee ${prefix}.parsed.gz ${id}.match_oligos.tsv.gz > /dev/null
    touch ${prefix}.plothist ${prefix}.hist ${id}.match.json
    echo '"${task.process}": {mprasuite: stub}' > versions.yml
    """
}
