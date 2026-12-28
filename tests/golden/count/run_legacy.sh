#!/bin/bash
# Produce the expected outputs of one golden data set with the unmodified legacy scripts, following
# the tasks of legacy/MPRAcount/MPRAcount.wdl:
#
#   run_legacy.sh DATASET_DIRECTORY ORIENTATION OUTPUT_DIRECTORY
#
# Run it in the legacy container (python with Biopython, perl, awk, R with ggplot2 and gridExtra).
# Perl writes rows in random order, so tables are stored sorted by barcode.
set -euo pipefail
export LC_ALL=C
data=$(realpath "$1") orientation=$2 out=$3
scripts=$(realpath "$(dirname "$0")/../../../legacy/MPRAcount/scripts")
mkdir -p "$out"
work=$(mktemp -d)
cd "$work"

replicates=$(cut -f2 "$data/acc_id.txt" | uniq)
for replicate in $replicates; do
    # MPRAcount_fileprep.sh: concatenate the files of a replicate
    awk -v r="$replicate" -v d="$data" -F'\t' '$2 == r {print d "/" $1}' "$data/acc_id.txt" | xargs cat > "$replicate.fastq.gz"
    python "$scripts/make_counts.py" "$PWD/$replicate.fastq.gz" "$replicate" "$orientation" 20 > /dev/null
    perl "$scripts/associate_tags.pl" "$replicate.match" "$data/dictionary.parsed" "$replicate.tag" "$orientation" 2> /dev/null
    printf '%s\t%s\n' "$replicate" "$PWD/$replicate.tag" >> OL_samples.txt
done
perl "$scripts/compile_bc_cs.pl" -ECSM -A 0.05 OL_samples.txt OL.count > OL.log 2> /dev/null
awk '{if(NR%7==1){sum=0;good=0;bc=0;over=0;}
      if(NR%7==1){printf "%s\t",$3; printf "%s\t", OL;}
      if(NR%7==3){sum+=3;bc+=$2;over+=$3;}
      if(NR%7==4){printf "%0.f\t", $2; printf "%0.f\t", $3;good+=$3;sum+=$3;bc+=$2;over+=$3;}
      if(NR%7==5){sum+=$3;bc+=$2;over+=$3;}
      if(NR%7==6){sum+=$3;bc+=$2;over+=$3;}
      if(NR%7==0){printf "%0.f\t", sum; printf "%.2f\t", good/(sum)*100; printf "%0.f\t", bc; printf "%0.f\t", over; printf "%.2f\n", good/(over)*100}
      }' OL.log > OL.stats
# count_QC.R stops at replicate names that R changes, but only after it has written the condition table
Rscript "$scripts/count_QC.R" "$data/acc_id.txt" OL.count OL "$PWD" > count_QC.txt 2>&1 || grep -q "undefined columns selected" count_QC.txt
Rscript "$scripts/bc_raw.R" OL_condition.txt OL.count OL "$PWD" 2> /dev/null

sorted() { head -n "$2" "$1"; tail -n +$(($2 + 1)) "$1" | sort; }
for table in OL.count OL_*.counts; do sorted "$table" 1 > "$out/$table"; done
for replicate in $replicates; do sorted "$replicate.tag" 0 > "$out/$replicate.tag"; done
cp OL.log OL.stats OL_condition.txt "$out"
cd / && rm -r "$work"
