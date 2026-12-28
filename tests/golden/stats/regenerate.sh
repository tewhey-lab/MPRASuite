#!/bin/bash
# Recompute every reference value in this directory from the *.counts.tsv and *.samples.tsv next to this
# script. Needs a processor with AVX-512 and the container of the legacy pipeline, given as the command that
# runs its Rscript:
#   RSCRIPT="apptainer exec -B $PWD tag_analysis.sif Rscript" tests/golden/stats/regenerate.sh
#
# The counts are rows of the OL26 experiments (ENCSR274WZF, ENCSR811QES; WTC11 has three RNA replicates) and,
# in *_allelic, their reference and alternative alleles side by side. Rows were drawn to cover what the model
# treats separately: failed regressions, dispersion outliers, dispersions at either bound or too low for the
# trend, searches that end in a grid, few counts. No row of these data is empty, so a few were emptied, in all samples or in one of
# the groups compared; their IDs say so.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
export OPENBLAS_CORETYPE=SkylakeX OPENBLAS_NUM_THREADS=4
oracle() {
    # shellcheck disable=SC2086  # a command with arguments
    ${RSCRIPT:?set it to the Rscript of the container} ../../legacy/stats_oracle.R "$@"
}
model() {
    local case=$1 input=$2 formula=$3
    shift 3
    oracle mode=deseq "out=$case" "counts=$input.counts.tsv" "samples=$input.samples.tsv" "formula=$formula" "$@"
}

oracle mode=numerics out=numerics
model joint OL26 '~ condition' 'pair=condition,A549,DNA;condition,K562,DNA'
model joint_constant_trend OL26 '~ condition' fit_type=mean pair=condition,A549,DNA
model joint_3_replicates OL26_WTC11 '~ condition' pair=condition,WTC11,DNA
model cell OL26 '~ 1' only=condition,A549 size_factors=0.81,1.32,1.07,0.96,1.43
# with up to four replicates the variance of the prior is simulated
model cell_2_replicates OL26 '~ 1' only=condition,GM12878,2 size_factors=0.88,1.16
model cell_3_replicates OL26_WTC11 '~ 1' only=condition,WTC11 size_factors=0.62,1.35,1.18
model cell_4_replicates OL26 '~ 1' only=condition,GM12878,4 size_factors=0.88,1.16,1.31,0.93
unpaired='~ material + allele + material:allele'
model unpaired OL26_A549_allelic "$unpaired" name=materialRNA.allelealt
model unpaired_3_replicates OL26_WTC11_allelic "$unpaired" name=materialRNA.allelealt
skew=versus=materialRNA.allelealt,materialDNA.allelealt
model nested OL26_A549_allelic '~ material + material:allele' size_factors=1 "$skew"
model paired OL26_A549_allelic '~ material + material:sample.n + material:allele' size_factors=1 "$skew"
