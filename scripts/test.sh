#!/bin/bash
# Run one tier of the tests. docs/TESTING.md says what each one is for and how to deal with a failure.
#
#   scripts/test.sh quick        Rust and Python unit tests: less than a minute once the code is built
#   scripts/test.sh golden       the commands against results of the original code, reviewed v2 results and simulated
#                                truth: a few minutes, needs neither network nor containers
#   scripts/test.sh workflow     the Nextflow pipeline with stand-ins for the commands; needs nextflow and nf-test
#   scripts/test.sh methods      the model against mpralm and MPRAnalyze where the answer is known, through the pipeline; needs
#                                nextflow, and containers or conda for the R packages: --nextflow '-profile conda'
#   scripts/test.sh snakeflow    the same reads through MPRAsnakeflow, the pipeline of IGVF, with its default settings and with
#                                comparable ones; needs nextflow, snakemake and conda
#   scripts/test.sh legacy       run the original code again and compare with the golden data; needs its containers:
#                                MPRASUITE_CONTAINERS=DIR, see tests/legacy/legacy.py
#   scripts/test.sh encode-lite  released ENCODE count tables to activity and variant effect, all experiments
#   scripts/test.sh encode-full  all steps from the released reads; days on one machine, so give --slurm
#
# The ENCODE tiers download what is missing to ENCODE_TRUTH=DIR and write to ENCODE_OUTDIR=DIR. The tiers methods and snakeflow
# write to COMPARISON_OUTDIR=DIR.
# More arguments go to the program that does the work: pytest, nf-test, run_methods.py, run_snakeflow.py, regenerate.py or
# run_encode.py, e.g.
#   scripts/test.sh golden -k quirk -x          scripts/test.sh encode-full --slurm --barcode-prefix GAT
# JOBS=N sets the number of tests that run at once (default: one per CPU).
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

usage() {
    sed -n '2,/^set -/s/^# \{0,1\}//p' "$0"
    exit 2
}

pytests() {
    python -m pytest -q -n "${JOBS:-auto}" "$@"
}

encode() { # tiers of tests/encode/manifest.tsv, then arguments of run_encode.py
    : "${ENCODE_TRUTH:?set it to a directory for the released files}" "${ENCODE_OUTDIR:?set it to a directory for the results}"
    python tests/encode/fetch.py --dest "$ENCODE_TRUTH" --tier "$1"
    shift
    python tests/encode/run_encode.py --truth "$ENCODE_TRUTH" --outdir "$ENCODE_OUTDIR" "$@"
}

[ $# -gt 0 ] || usage
tier=$1
shift
case $tier in
    quick)
        scripts/dev-build.sh
        # mpra-py is a Python module: it has no Rust tests and cannot be linked into a test program
        cargo test --release --quiet --manifest-path rust/Cargo.toml --workspace --exclude mpra-py
        pytests tests/unit "$@"
        ;;
    golden)
        scripts/dev-build.sh
        pytests -m "not legacy" tests/golden tests/nextflow tests/comparison "$@"
        ;;
    workflow) nf-test test "$@" ;;
    methods | snakeflow)
        : "${COMPARISON_OUTDIR:?set it to a directory for the results}"
        python "tests/comparison/run_$tier.py" --outdir "$COMPARISON_OUTDIR/$tier" "$@"
        ;;
    legacy)
        python tests/legacy/regenerate.py "$@"
        # the counting scripts have golden data of their own
        for image in "$MPRASUITE_CONTAINERS"/mprasuite_v1{.sif,}; do
            [ -e "$image" ] || continue
            export MPRASUITE_LEGACY_EXEC="${APPTAINER:-apptainer} exec -B $PWD,${TMPDIR:-/tmp} $image"
            python -m pytest -q --no-skips -m legacy tests/golden/count
            break
        done
        ;;
    encode-lite) encode model,counts --steps model "$@" ;;
    encode-full) encode model,counts,countfq,dict,dictfq,ref "$@" ;;
    *) usage ;;
esac
