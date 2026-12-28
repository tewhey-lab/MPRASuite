#!/bin/bash
# Regenerate expected/, expected_repaired/ and rcompat/expected/ with the original R code (R 4.1.2, DESeq2 1.34.0).
#
#   run_legacy.sh "apptainer exec -B /path tag_analysis.sif" [repaired]
#
# With "repaired", only expected_repaired/ is made.
# The argument is the command that runs a program inside the legacy container (tag_analysis, which made
# the ENCODE files). It must see this repository and $TMPDIR. Takes about 5 minutes. Use an Intel CPU with
# AVX-512 and at least 2 cores, as for the ENCODE files: with other kernels of the linear algebra library,
# fits that do not converge differ in the third digit.
set -euo pipefail
export GOLDEN=$(cd "$(dirname "$0")" && pwd)
frozen=$(cd "$GOLDEN/../../legacy/frozen/MPRAmodel" && pwd)
work=$(mktemp -d)

run() { # name, script, attributes, extra arguments of MPRAmodel, files to keep (regex), replicates to leave out
    local folder=expected/$1 script=$frozen/$2
    if [ "$2" = repaired.R ]; then folder=expected_repaired/$1 script=$work/repaired.R; fi
    mkdir -p "$work/$folder" "$GOLDEN/$folder"
    (cd "$work/$folder" && $box Rscript "$GOLDEN/run_legacy.R" "$script" "$3" "$4" "${6-}" >log 2>&1) || { tail "$work/$folder/log"; exit 1; }
    for f in "$work/$folder/results/"*; do
        if [[ $(basename "$f") =~ $5 ]]; then gzip -9nc "$f" >"$GOLDEN/$folder/$(basename "$f").gz"; fi
    done
    echo "$folder: $(ls "$GOLDEN/$folder" | wc -l) files"
}
box=$1
dev=MPRAmodel_20221220_5c7386f.R

# the original program with its errors repaired, for the presets without --reproduce-errors
patch -s -o "$work/repaired.R" "$frozen/$dev" "$GOLDEN/repaired.patch"
tables='(K562|HepG2)_(emVAR|20000101.out)' hepg2=hepg2_r1,hepg2_r2,hepg2_r3,hepg2_r4
run paired     repaired.R consistent.attributes "paired = T" "$tables"
run named      repaired.R named.attributes "paired = T" emVAR_glm
run unpaired   repaired.R consistent.attributes "" "$tables"
run bonferroni repaired.R consistent.attributes "paired = T, correction = 'BF', cutoff = 1e-6" emVAR
run exclude    repaired.R consistent.attributes "paired = T" "$tables" $hepg2
run unequal    repaired.R consistent.attributes "paired = T" 'K562_emVAR_glm' k562_r2
for method in ssn ro nc; do
    run $method repaired.R consistent.attributes "method = '$method', tTest = F, DEase = F" "$tables"
done
[ "${2-}" != repaired ] || exit 0

run nested   MPRAmodel_v1.0.3.0_6a49cec.R  several.attributes "" .
run paired   MPRAmodel_20221220_e37cc0a.R  single.attributes  "paired = T" .
run unequal  MPRAmodel_20221220_e37cc0a.R  single.attributes  "paired = T" 'K562_emVAR_glm' k562_r2
run unpaired $dev several.attributes "" .
run bonferroni $dev single.attributes "correction = 'BF', cutoff = 0.05" emVAR
run exclude  $dev single.attributes "exclList = 'HepG2'" 'K562_2'
for method in ssn ro mn; do
    run $method $dev single.attributes "method = '$method', tTest = F, DEase = F" '(K562|HepG2)_20000101.out'
done
run nc $dev plain.attributes "method = 'nc', tTest = F, DEase = F" '(K562|HepG2)_20000101.out'
(cd "$GOLDEN/rcompat" && $box Rscript oracle.R)
echo "logs in $work"
