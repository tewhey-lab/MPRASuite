// Expected number of distinct barcodes at greater sequencing depth
process PRESEQ {
    tag "${id}"
    label 'process_single'
    // Not part of the MPRASuite image
    conda 'bioconda::preseq=3.2.0'
    container 'quay.io/biocontainers/preseq:3.2.0--hdcf5f25_6'

    input:
    tuple val(id), path(hist)

    output:
    tuple val(id), path("${hist}.preseq", arity: '0..*'), emit: curve
    tuple val(id), path("${id}.preseq.log"), emit: log
    path 'versions.yml', topic: 'versions'

    script:
    """
    # preseq exits with 1 when the histogram is too small or too shallow to extrapolate. That says something about the
    # library, not about the run, so it is only logged.
    status=0
    preseq lc_extrap -H ${hist} -o ${hist}.preseq -s 25000000 -n 1000 -e 1000000000 -D 2> ${id}.preseq.log || status=\$?
    if [ \$status -eq 1 ]; then
        rm -f ${hist}.preseq
        echo "preseq could not extrapolate, no curve is written" >> ${id}.preseq.log
    elif [ \$status -ne 0 ]; then
        cat ${id}.preseq.log >&2
        exit \$status
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        preseq: \$(preseq 2>&1 | sed -n 's/^Version: *//p')
    END_VERSIONS
    """

    stub:
    """
    touch ${hist}.preseq ${id}.preseq.log
    echo '"${task.process}": {preseq: stub}' > versions.yml
    """
}
