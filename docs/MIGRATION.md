# From the Cromwell pipeline to MPRASuite 2

The three pipelines MPRAmatch, MPRAcount and MPRAmodel are now steps of one Nextflow pipeline. There is no configuration
file to source, no JSON to fill in and no R script to edit: everything is a parameter of `nextflow run main.nf`. FASTQ files
are no longer copied or concatenated. [USAGE.md](USAGE.md) describes the new pipeline; this page translates the old one.

The old pipeline is kept unchanged in `legacy/`, as the reference that the new one is tested against.

## Commands

| before | now |
| --- | --- |
| `bash MPRAmatch_run.sh OL111_MPRAmatch.config` | `nextflow run main.nf -profile apptainer --step match --match_acc_id OL111_acc_id.txt --reference oligos.fa.gz` |
| `sbatch -J OL111 MPRAmatch_run_slurm.sh OL111_MPRAmatch.config` | the same with `-profile slurm,apptainer`, or `-profile sumner,apptainer` at JAX |
| `bash MPRAcount_run.sh OL111_MPRAcount.config` | `nextflow run main.nf ... --step count --count_acc_id OL111_acc_id_reps.txt --library OL111 --dictionary OL111.merged.match.enh.mapped.barcode.ct.parsed` |
| `Rscript OL111_analysis_sub.R` | `nextflow run main.nf ... --step model --library OL111 --counts OL111.count --condition OL111_condition.txt --attributes OL111.attributes` |

All three at once need neither `--step` nor the intermediate files:

    nextflow run main.nf -profile apptainer --match_acc_id OL111_acc_id.txt --count_acc_id OL111_acc_id_reps.txt \
        --reference oligos.fa.gz --attributes OL111.attributes --outdir results

**The defaults are not the old behaviour.** `--preset v2`, the default, corrects defects of the old pipeline, so numbers
change. Add `--preset mprasuite-1.0` to extend an analysis that was made with release 1.0 by the same method, or see
[Reproducing old results](#reproducing-old-results).

## FASTQ lists

`--match_acc_id` and `--count_acc_id` read the old `acc_id` files as they are, separated by tabs or spaces, patterns such as
`S1_L00[1-2]_R1_001.fastq.gz` included. The library id of `--match_acc_id` is the name before `_r1` and `_r2`. Things that
the old scripts let pass are now errors, or are reported:

* a FASTQ file listed twice for one replicate, which counted its reads twice;
* a different number of read 1 and read 2 files, or an order that pairs different lanes. The names of the reads are
  compared as well, because file names can hide it: files from ENCODE are named by accession, and sorting those of OL26 or
  OL31 pairs read 1 of one lane with read 2 of another;
* one replicate name for two samples;
* a file that uses accessions instead of paths in the first column. Write the paths of the downloaded files;
* a list without a DNA replicate.

The old model needed cell type `DNA` for the plasmid, and lists that say `Plasmid` had to be corrected by hand in the
condition file. That is no longer necessary if the fourth column says `DNA`.

For new experiments the [samplesheet](USAGE.md#samplesheet) is the better format: it holds both kinds of sequencing and any
number of libraries.

## Configuration files

| MPRAmatch_config.file | now |
| --- | --- |
| `gitrepo_dir` | the path of `main.nf` |
| `mpra_container`, `singularity` | `-profile apptainer -with-apptainer mprasuite.sif` |
| `acc_file` | `--match_acc_id` |
| `fasta` | `--reference` |
| `proj` | taken from the list |
| `results_dir`, `library_rerun_name` | `--outdir`. No time stamp is added: give every run that you want to keep its own directory |
| `MPRAmatch_json` | parameters, see below; to keep them in a file, `-params-file` |

| MPRAcount_config.file | now |
| --- | --- |
| `mpramatch_dir` | `--dictionary`, the path of the dictionary itself |
| `acc_reps_file` | `--count_acc_id` |
| `proj` | `--library` |
| `library_rerun_name` | `--outdir` |
| `MPRAcount_json` | parameters, see below |

| MPRAmodel_config.file | now |
| --- | --- |
| `count_proj`, `cond_proj`, `attr_proj` | `--counts`, `--condition`, `--attributes` |
| `proj`, `prefix` | `--library` |
| `negCtrl`, `posCtrl` | `--neg_ctrl`, `--pos_ctrl` |
| `mpracount_output_folder` | `--outdir` |
| `proj_options` | parameters, see below |

## JSON keys

| MPRAmatch | now | |
| --- | --- | --- |
| `read_a`, `read_b` | samplesheet or `--match_acc_id` | |
| `reference_fasta` | `--reference` | |
| `attributes` | `--satmut_attributes` | `--attributes` is the table for the model |
| `barcode_orientation` | `--barcode_orientation` | 2 if read 1 starts with the barcode, 1 if read 2 does |
| `read_b_number` | `--barcode_orientation` | release 1.0 ignores this key, although its template has it: it always used 2 |
| `bc_len` | `--barcode_length` | |
| `bc_offset` | `--barcode_offset` | **subtract 1.** The old value counts from 1, the new one is the number of bases before the barcode: 22 becomes 21 |
| `barcode_link`, `oligo_link`, `end_oligo_link` | the same names | not needed if they are TCTAGA, AGTG and CGTC, with the sizes 38 and 16: `v2` knows these linkers completely. For other ones, better give `--linker` and `--end_linker`, see [the linkers](USAGE.md#the-linkers) |
| `bc_link_size`, `end_link_size` | `--barcode_link_size`, `--end_link_size` | |
| `seq_min` | `--min_sequence` | |
| `enh_min`, `enh_max` | `--min_oligo`, `--max_oligo` | |
| `read_len`, `frag_len`, `min_overlap` | `--read_length`, `--fragment_length`, `--min_overlap` | |
| `thread`, `mem` | | [resources](USAGE.md#resources) |
| `id_out` | library id | |
| `working_directory`, `out_directory` | | not needed; `--outdir` |

| MPRAcount | now | |
| --- | --- | --- |
| `parsed` | `--dictionary` | |
| `acc_id`, `replicate_fastq`, `replicate_id` | samplesheet or `--count_acc_id` | |
| `barcode_orientation` | `--count_barcode_orientation` | not the value of MPRAmatch, see below |
| `bc_len` | `--barcode_length` | |
| `flags`: `-A 0.05` | `--max_error` | |
| `flags`: `-ECSM` | | the columns are always written |
| `id_out` | `--library` | |
| `working_directory`, `out_directory` | | not needed; `--outdir` |

**Orientation.** `MPRAcount.wdl` says that it "requires the same barcode_orientation as MPRAmatch". That was wrong. In
MPRAmatch the option tells which read of a pair starts with the barcode, and the dictionary holds the same barcodes either
way. In MPRAcount it tells on which strand the counting reads are. If read 1 and read 2 of the library are swapped, set
`--barcode_orientation 1` and nothing else: with `--count_barcode_orientation 1` as well, no barcode would be found.
`--count_barcode_orientation 1` is for counting reads that start with the reverse complement of the barcode.

**Offset.** `--barcode_offset`, like the old `bc_offset`, is about the library reads only. MPRAcount had no such option: its
reads had to start with the barcode. For reads that do not, there is `--count_barcode_offset` now.

## Arguments of MPRAmodel()

| argument | now | |
| --- | --- | --- |
| `countsData`, `attributesData`, `conditionData` | `--counts`, `--attributes`, `--condition` | file names; the condition file has no header |
| `filePrefix`, `projectName` | `--library` | |
| `negCtrlName`, `posCtrlName` | `--neg_ctrl`, `--pos_ctrl` | same defaults, `negCtrl` and `expCtrl` |
| `exclList` | `--exclude` | `--exclude K562,HepG2` |
| `method`, `cutoff`, `correction` | `--method`, `--cutoff`, `--correction` | same values |
| `tTest`, `DEase` | `--ttest`, `--glm` | `true` or `false` |
| `paired` | `--paired` | on by default now, also with different numbers of plasmid and RNA replicates; none is left out |
| `plotSave` | `--plots` | |
| `altRef`, `upDisp`, `prior` | | dropped; the defaults of release 1.0 are always used |
| `cSkew`, `raw`, `color_table` | | dropped; they had no effect or only changed colours |

## Results

Names and columns of the tables are kept, so that scripts which read them still work. With the preset `v2` the large ones are
compressed; `--gzip false` turns that off.

| file | |
| --- | --- |
| `<id>.merged.match.enh.mapped.barcode.ct.parsed`, `.ct.plothist`, `.ct.hist` | same names and columns, in `<id>/match/` |
| `<id>.merged.match.enh.mapped.barcode.ct.hist.preseq` | only with `--preseq` |
| `<id>_barcode_qc.pdf` | replaced by `match/qc/` and `<id>.match.json` |
| `<id>.count`, `<id>_<cell>.counts`, `<id>_condition.txt`, `<id>.stats`, `<id>.log` | same names, in `<id>/count/`. `.stats` has a header and the project name now; `--legacy_stats true` leaves the header out |
| `<replicate>.tag` | only with `--write_tags true` |
| `<replicate>.match` | replaced by `count/barcodes/<replicate>.barcodes.tsv.gz`, one line per barcode instead of one per read |
| `<id>_<cell>_agg_count_QC.pdf`, `..._indv_rep_barcode_QC.pdf`, `..._indv_rep_counts_QC.pdf`, `<id>_read_stats.pdf` | replaced by one figure per library in `count/qc/` |
| `results/*.out` | same names and columns, in `<id>/model/`. Values that could not be computed are NA: fold changes without reads in plasmid or RNA and, in `v2`, skews that were not tested, which used to be 0 or missing. `v2` pairs the alleles by default, so its variant files are named `..._emVAR_glm_paired_<date>.out`; `--paired false` gives `..._emVAR_glm_<date>.out`. It adds three columns at the end that say [how much a result depends on single barcodes](USAGE.md#how-much-a-result-depends-on-single-barcodes) |
| `results/*.bed` | same name, but now a real BED file: `#chr` starts with `chr`, `start` and `stop` are filled, rows are sorted by position and those without one are left out; `log10pval` and `log10fdr` are now `minus-log10pval` and `minus-log10fdr`. `--reproduce_errors` writes the old columns |
| `plots/` | new figures: `<id>_<date>_normalization.png` replaces `..._Normalized_FC_Density_<cell>.pdf`, `..._replicates.png`, a correlation matrix, replaces the scatter plots `..._Cor_mat*.png` and `..._<cell>_cor.png`, `..._activity_<cell>.png` replaces `..._logFC_<cell>.pdf` and `..._controls.pdf`, and `..._skew_<cell>.png` is new |
| `sessionInfo.txt` | `<id>.model.json` and `pipeline_info/software_versions.yml` |
| `.merged.extendedFrags.fastq`, `.merged.match`, `.merged.reject`, `.match.enh.fa.gz`, `.bam`, `.log`, `.mapped`, `.sort`, `.ct` | no longer written. The numbers of reads that were in `.log` and `.reject` are in `<id>.match.json` |
| `cromwell-executions/`, `inputs/` with concatenated FASTQ files | gone; the work directory of Nextflow holds links to the FASTQ files |

New are `<id>.oligo_counts.tsv.gz` with the counts summed up by oligo, the JSON summaries of each step, `<id>.report.html`, and
`pipeline_info/run_<time>.json`, which lists the command, all parameters and all input files.

## Reproducing old results

A preset is the method of a release without its errors. Nearly all numbers are those of the release: [COMPATIBILITY.md](COMPATIBILITY.md) lists the
errors and what they changed. **For the released files exactly, add `--reproduce_errors`.** For the libraries in ENCODE the
accession works as preset name:

| library | for example | preset | names of the controls | variant effect files |
| --- | --- | --- | --- | --- |
| OL31 | ENCSR753ZRI | `encode-2022-09` | `ctrl_neg`, `ctrl_pos` | `OL31_<cell>_DE_ase_<date>.out` |
| OL41, OL42 | ENCSR971PLA | `encode-2022-09` | `ctrl_neg`, `ctrl_pos` | `OL42_<cell>_DE_ase_<date>.out` |
| OL26 | ENCSR274WZF, ENCSR811QES | `encode-2022-12` | `Ctrl_neg`, `Ctrl_exp` | `OL26_<cell>_emVAR_glm_paired_<date>.out` |
| OL50 | ENCSR909JVP | `encode-2023-02` | `ctrl_neg-Yu-ORF`, `ctrl_pos` | none released |

For example, all of OL26 from FASTQ files, with the names of its controls and the date of the release in the file names:

    nextflow run main.nf -profile slurm,apptainer --preset ENCSR274WZF --library OL26 \
        --match_acc_id OL26_acc_id.txt --count_acc_id OL26_acc_id_reps.txt \
        --reference ENCFF575CRG.fasta.gz --attributes Encode_T2D_OL26.attributes \
        --neg_ctrl Ctrl_neg --pos_ctrl Ctrl_exp --date 20221220

OL50 is a saturation mutagenesis library. Its dictionary also needs `--satmut_attributes`, a table with the columns `ID` and
`sat_ref_parent`; without it, some conflicts between barcodes are decided differently, and `match` warns.

### From the files on the ENCODE portal

ENCODE has one count table per cell type, in separate experiments. The model needs all of a library, because they were normalised
together. Give them to `--counts`, separated by commas. The attributes are the first columns of any activity table.

| library | count tables | attributes |
| --- | --- | --- |
| OL26 | ENCFF170ZCE, ENCFF612QAE, ENCFF933XSH, ENCFF118YOD, ENCFF330UMC | first 11 columns of ENCFF106TMP |
| OL31 | ENCFF307HBZ, ENCFF359KJL, ENCFF035HKU, ENCFF759PPO, ENCFF771HPB | first 11 columns of ENCFF842RUM |
| OL50 | ENCFF526SMM, ENCFF769XOF | first 14 columns of ENCFF731PHB, which include `sat_ref_parent` |

For OL26:

    counts=(ENCFF170ZCE ENCFF612QAE ENCFF933XSH ENCFF118YOD ENCFF330UMC)
    cut -f1-11 ENCFF106TMP.tsv > OL26.attributes
    # replicates and their cell types, from the headers of the tables
    for f in "${counts[@]}"; do head -n 1 $f.tsv; done | tr '\t' '\n' |
        awk '/_r[0-9]+$/ && !seen[$0]++ {cell = $0; sub(/_r[0-9]+$/, "", cell)
             print $0 "\t" (cell == "plasmid" ? "DNA" : toupper(cell))}' > OL26_condition.txt
    nextflow run main.nf -profile slurm,apptainer --preset ENCSR274WZF --reproduce_errors --library OL26 \
        --counts "$(printf '%s.tsv,' "${counts[@]}" | sed 's/,$//')" --condition OL26_condition.txt \
        --attributes OL26.attributes --neg_ctrl Ctrl_neg --pos_ctrl Ctrl_exp

The tables in `OL26/model/results/` are then the released ones, byte for byte: `cmp OL26_K562_emVAR_glm_paired_*.out
ENCFF262PXE.tsv`. The same holds for the other two libraries. It takes about three minutes for each. Without `--reproduce_errors` you get the
corrected tables.

To get the released numbers and not nearly the released numbers:

* **Start from the released dictionary**, with `--dictionary`. The original matching depended on the order in which threads
  finished, so that a few barcodes come out differently each time.
* **List the replicates in the order of the original run**, which is the order of the columns of the released count table.
* **Model all cell types of the original run together.** They were normalised together, so the results for one cell type depend
  on the others.

What this gives for OL31, whose files the [example](USAGE.md#a-real-library) downloads:

| start | with `--preset ENCSR753ZRI --reproduce_errors` and | compared with | |
| --- | --- | --- | --- |
| reads | `--input`, `--reference` | dictionary ENCFF145MGE | 713 of 17.4 million barcodes differ |
| | | K562 counts ENCFF759PPO | 3 barcodes missing, 4 too many, of 11.7 million; no count differs |
| dictionary ENCFF145MGE | `--input`, `--dictionary` | K562 counts ENCFF759PPO | identical |
| counts of all five cell types | `--counts`, `--condition`, `--attributes` | activity and variant effects, ten files | identical, byte for byte |

The released count tables also list the barcodes that were seen only in another cell type of the library, with zeros.

`--normalization_offsets` replaces the normalisation that the model computes by the factors of an earlier run, for example
`K562=0.8606,HepG2=0.8684`. The released results are reproduced without it.
