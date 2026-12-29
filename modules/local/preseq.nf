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
    # Scale the extrapolation horizon to at least 3x the observed read depth (minimum 1B reads)
    extrap=\$(awk '{s += \$1 * \$2} END {e = int(3 * s); print (e > 1000000000 ? e : 1000000000)}' "${hist}")
    # preseq exits with 1 when the histogram is too small or too shallow to extrapolate. That says something about the
    # library, not about the run, so it is only logged when the error message confirms an extrapolation limit.
    status=0
    preseq lc_extrap -H "${hist}" -o "${hist}.preseq" -s 25000000 -n 1000 -e "\${extrap}" -D ${task.ext.args ?: ''} 2> "${id}.preseq.log" || status=\$?
    if [ \$status -eq 1 ] && grep -Eqi 'max count|too few|too shallow|cannot extrapolate|defects|interpolation|insufficient|failed|zero' "${id}.preseq.log"; then
        rm -f "${hist}.preseq"
        echo "preseq could not extrapolate, no curve is written" >> "${id}.preseq.log"
    elif [ \$status -ne 0 ]; then
        cat "${id}.preseq.log" >&2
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
