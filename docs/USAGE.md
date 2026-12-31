# Running MPRASuite

MPRASuite takes the sequencing data of a massively parallel reporter assay to oligo activity and allelic skew, in three
steps. Each can run alone or together with the others.

| step | from | to |
| --- | --- | --- |
| `match` | paired reads of the plasmid library, oligo sequences | which oligo each barcode belongs to (the dictionary) |
| `count` | reads of the barcodes in DNA and RNA, dictionary | barcode and oligo counts of every replicate |
| `model` | counts, oligo attributes | activity of every oligo, allelic skew of every variant |

Coming from the Cromwell version? [MIGRATION.md](MIGRATION.md) translates its commands, settings and file names. Its
FASTQ lists work unchanged.

## Requirements

Nextflow 25.04 or later with Java 17 or later, and one way to provide the `mprasuite` command:

| profile | provides |
| --- | --- |
| `-profile docker` | a container run by Docker |
| `-profile apptainer` or `singularity` | the same container run by Apptainer or Singularity |
| `-profile conda` | a Conda environment, compiled from this source tree on first use, which takes about five minutes |
| none | whatever is on your `PATH`, for example after `pip install .` |

No image is published yet; [containers/README.md](../containers/README.md) shows how to build one. A further profile says
where tasks run, for example `-profile slurm,apptainer`. Without one they run on the machine where you start Nextflow.

Check the installation with a small simulated library. It goes through all steps in less than a minute, plus the time to get
the image or environment:

    nextflow run main.nf -profile test,conda

## Examples

A whole experiment. The samplesheet lists the FASTQ files:

    nextflow run main.nf -profile slurm,apptainer \
        --input samplesheet.csv --reference oligos.fa.gz --attributes OL111.attributes --outdir results

Only the dictionary, for example while the RNA is still being sequenced:

    nextflow run main.nf --input samplesheet.csv --reference oligos.fa.gz --step match

Count with a dictionary that exists, then model. Match rows of the samplesheet are not used:

    nextflow run main.nf --input samplesheet.csv --attributes OL111.attributes \
        --dictionary OL111.merged.match.enh.mapped.barcode.ct.parsed.gz

Model a count table that exists, with another normalisation:

    nextflow run main.nf --library OL111 --counts OL111.count --condition OL111_condition.txt \
        --attributes OL111.attributes --method ssn

The FASTQ lists of the old pipeline, as they are:

    nextflow run main.nf --match_acc_id OL111_acc_id.txt --count_acc_id OL111_acc_id_reps.txt \
        --reference oligos.fa.gz --attributes OL111.attributes

Options can also be kept in a file, `-params-file run.yml`:

    input: samplesheet.csv
    reference: oligos.fa.gz
    attributes: OL111.attributes
    exclude: HepG2

**One dash or two.** Options with one dash (`-profile`, `-resume`, `-params-file`) belong to Nextflow, those with two to
MPRASuite. The parameters of MPRASuite are written with underscores. A misspelt one stops the run before anything starts. In a parameter or
configuration file, which may also serve other pipelines, a name that is not close to any parameter only gives a warning.

**Which steps run.** Without `--step`, every step for which there are inputs. The first lines of the output say which steps
that is, and why others are left out. With `--step`, exactly those steps run, and a missing input is an error.

**After a failure**, correct the cause and repeat the command with `-resume`. Tasks that had finished are not repeated.
The same holds after a change: with another `--method`, only the model runs again, and with more memory or CPUs nothing that
had finished. After an update of MPRASuite, start without `-resume`: if `mprasuite` comes from your `PATH`, Nextflow does not
notice that it has changed.

### A real library

OL31 tests 58,181 oligos around variants from genome-wide association studies. Its reads are in ENCODE: two lanes for
`match`, and for `count` five plasmid and six K562 replicates, each sequenced three to five times.
[assets/samplesheet_OL31.csv](../assets/samplesheet_OL31.csv) has one row per file or pair of files:

    library,step,replicate,celltype,material,fastq_1,fastq_2
    OL31,match,,,,ENCFF722XBK.fastq.gz,ENCFF174BVC.fastq.gz
    OL31,match,,,,ENCFF462XMD.fastq.gz,ENCFF985ZYD.fastq.gz
    OL31,count,plasmid_r1,DNA,DNA,ENCFF037RHL.fastq.gz,
    OL31,count,plasmid_r1,DNA,DNA,ENCFF126THK.fastq.gz,
    ...

This downloads the files, 56 GB, and runs every step. The attributes table was not released on its own, but it is the first
eleven columns of every released activity table:

    python tests/encode/fetch.py --dest encode --library OL31 --tier dictfq,countfq,ref
    python tests/encode/fetch.py --dest encode --accession ENCFF842RUM
    cut -f1-11 encode/OL31/ENCFF842RUM.tsv > encode/OL31/OL31.attributes
    cp assets/samplesheet_OL31.csv encode/OL31/

    nextflow run main.nf -profile slurm,apptainer \
        --input encode/OL31/samplesheet_OL31.csv --reference encode/OL31/ENCFF431PJJ.fasta.gz \
        --attributes encode/OL31/OL31.attributes --neg_ctrl ctrl_neg --pos_ctrl ctrl_pos --outdir results

`--neg_ctrl` and `--pos_ctrl` are needed because the controls have other names than usual in the column `project` of the
attributes. After about a quarter of an hour, `results/OL31/OL31.report.html` shows 15.8 million barcodes with one oligo, 257 per
oligo in the median, 24,949 oligos active in K562, and 4,368 variants with allelic skew at an FDR of 10%, 1,558 of them supported by their barcodes.
[Resources](#resources) lists what each task needed.

## Samplesheet

`--input` is a CSV file with a header and one row per FASTQ file or pair of files.
[assets/samplesheet_example.csv](../assets/samplesheet_example.csv) is an example.

| column | `match` rows | `count` rows |
| --- | --- | --- |
| `library` | library id, the prefix of all its result files | the same |
| `step` | `match` | `count` |
| `replicate` | empty | name of the replicate, a column of the count table |
| `celltype` | empty | cell type, or `DNA` for the plasmid |
| `material` | empty | `DNA` or `RNA` |
| `fastq_1` | read 1 | the read that starts with the barcode |
| `fastq_2` | read 2 | empty |

* **Lanes and top-up runs.** Give each its own row. Rows with the same `library` and `replicate` are one replicate: their
  reads are counted together, and never mixed with those of another replicate. There is no need to concatenate files.
* **Order.** Replicates appear in the count table in the order of the samplesheet.
* **DNA.** RNA is compared with the replicates of cell type `DNA`. If no row has that cell type and all rows with material
  `DNA` share another one, such as `Plasmid`, those replicates are used and called `DNA` in the results.
* **Several DNA references**, such as the genomic DNA of each cell type in a lentiviral assay, stop the run: RNA is compared with
  one. Make each cell type its own library, with its genomic DNA as cell type `DNA`, and give all of them the same `--dictionary`.
* **Names** of libraries, replicates and cell types consist of letters, digits, `.`, `_` and `-`.
* **Paths** that are not absolute start at the directory of the samplesheet. `https://` and `s3://` work too.

### Several libraries

One samplesheet can list any number of libraries. Files that they share are given as parameters, such as `--dictionary`. For
files that differ, `--libraries` names a CSV file with one row per library, as in
[assets/libraries_example.csv](../assets/libraries_example.csv):

| column | same as parameter |
| --- | --- |
| `library` | |
| `reference`, `satmut_attributes`, `dictionary`, `attributes`, `counts`, `condition` | `--reference`, ... |

Only `library` is required, and cells may be empty. A file in this table wins over the parameter. Libraries may start at
different steps: one with `counts` and `condition` is only modelled and needs no row in the samplesheet.

## Parameters

`nextflow run main.nf --help` prints this list. Values are checked before the run starts.

### Inputs

| parameter | |
| --- | --- |
| `--input` | samplesheet |
| `--libraries` | table of the files of each library |
| `--reference` | oligo sequences, FASTA, may be gzipped; for `match` |
| `--satmut_attributes` | attributes with the column `sat_ref_parent`; for `match` of a saturation mutagenesis library with the preset of an earlier release |
| `--dictionary` | existing dictionary, `.ct.parsed` or `.ct.parsed.gz`; replaces `match` |
| `--attributes` | oligo attributes; for `model`, and with `match` for comparing the two alleles of each variant in the [report](#five-checks) |
| `--counts` | existing count table, by barcode (`.count`) or by oligo, or several of the same library, separated by commas, if its cell types or replicates are in different tables; replaces `match` and `count` |
| `--condition` | replicate and cell type of the columns of `--counts`, no header |
| `--match_acc_id`, `--count_acc_id` | FASTQ lists of the old pipeline, instead of `--input` |
| `--library` | library id, where nothing else gives it: with `--count_acc_id` or `--counts` |

### Run

| parameter | default | |
| --- | --- | --- |
| `--step` | what the inputs allow | steps to run: `match`, `count`, `model`, separated by commas |
| `--preset` | `v2` | method of a release, see [Presets](#presets) |
| `--reproduce_errors` | `false` | with the preset of an earlier release: also repeat its errors, to get the released files exactly |
| `--outdir` | `results` | directory for the results |
| `--publish_dir_mode` | `copy` | `copy`, `link` or `symlink`; with `symlink` the results vanish with the work directory |
| `--preseq` | `false` | also estimate how many barcodes deeper sequencing would find |
| `--mpralm` | `false` | also analyse the counts with mpralm, see [Other methods](#other-methods) |
| `--mpralm_min_dna` | `10` | smallest plasmid count, in every plasmid replicate that mpralm uses, of an oligo it is given. `0` passes every oligo with an RNA read |
| `--mpranalyze` | `false` | also analyse the counts with MPRAnalyze |
| `--mpranalyze_pools` | `10` | groups into which the barcodes of each oligo are added up for MPRAnalyze. 0: every barcode on its own, which takes a minute for each variant with 100 barcodes per allele, and three quarters of an hour with 300 |
| `--mpranalyze_replicates` | `separate` | RNA replicates in the skew test of MPRAnalyze. `summed`: added up, so that a barcode counts once; variants with fewer than 20 barcodes for the alternative allele have no p-value then |
| `--barcode_model` | `false` | also model every single barcode, see [The barcode model](#the-barcode-model). More precise effect sizes and p-values calibrated on the data itself, at hours of CPU for the first cell type of a library. Needs barcode-level counts and `pip install 'mprasuite[barcode-model]'` |
| `--barcode_model_prior` | `false` | with `--barcode_model`, also give skews shrunk by a prior learned from the data. For estimation only: the p-values stay the likelihood-ratio ones |
| `--help` | `false` | print the parameters and stop |

### Presets

A preset sets all the options below. `v2` is the current method. The others are the methods of older releases, to repeat or extend
old analyses. They leave out the errors of the old programs, which [COMPATIBILITY.md](COMPATIBILITY.md#errors-that-the-presets-leave-out) lists.
`--reproduce_errors` puts them back.

| preset | method of |
| --- | --- |
| `v2` | |
| `mprasuite-dev` | MPRASuite dev branch, November 2025 |
| `mprasuite-1.0` | MPRASuite 1.0 |
| `encode-2022-09` | ENCODE releases of OL31, OL41 and OL42 |
| `encode-2022-12` | ENCODE release of OL26 |
| `encode-2023-02` | ENCODE release of OL50 |

The accession of an ENCODE experiment of these libraries is also accepted, for example `ENCSR274WZF`; [here is the list](COMPATIBILITY.md).

Every option can be set on its own. It then replaces the value of the preset; all others keep it. The second column is the
value in `v2`.

**For several steps**

| parameter | v2 | |
| --- | --- | --- |
| `--barcode_length` | 20 | bases |
| `--max_error` | 0.05 | largest accepted alignment error, as a fraction of the oligo length; `match` and `count` |
| `--gzip` | true | compress the dictionary and the count tables |
| `--legacy_method` | false | rules and statistics of the old `match` and `model` code, [listed here](COMPATIBILITY.md#what-the-presets-change) |

**Match**

| parameter | v2 | |
| --- | --- | --- |
| `--barcode_orientation` | 2 | which read of a pair starts with the barcode. 2: read 1; 1: read 2 |
| `--barcode_offset` | 0 | bases before the barcode in that read |
| `--linker` | TCTAGAGGTTCGTCGACGCGATCGCAGGAGCCGCAGTG | all bases between barcode and oligo, see [the linkers](#the-linkers) |
| `--end_linker` | CGTCAAGCGGCCAGTT | all bases after the oligo |
| `--barcode_link` | TCTAGA | if the complete linker is not known: its first bases, |
| `--oligo_link` | AGTG | its last bases, |
| `--barcode_link_size` | 38 | and its length |
| `--end_oligo_link` | CGTC | if the complete end linker is not known: its first bases |
| `--end_link_size` | 16 | and its length |
| `--min_sequence` | 100 | shortest merged read that is used |
| `--min_oligo` | 50 | shortest accepted oligo |
| `--max_oligo` | 210 | longest accepted oligo |
| `--read_length` | 250 | read length, for merging read pairs |
| `--fragment_length` | 274 | fragment length, for merging read pairs |
| `--fragment_sd` | 25 | its standard deviation |
| `--min_overlap` | 10 | shortest accepted overlap of the two reads |
| `--max_second_share` | 0.1 | how many reads a second oligo of a barcode may have, as a share of those of the main one, see [barcodes with a second oligo](#barcodes-with-a-second-oligo) |
| `--max_similar_share` | 0.3 | the same for one that is similar to the main oligo, unless both match perfectly |
| `--similar_within` | 0.05 | two oligos are similar if at most this fraction of their bases differs |
| `--missing_linker` | reject | reads without a linker: `reject` leaves them out, `cut-by-position` cuts them where it should be, see [the linkers](#the-linkers); `reuse-previous` is an error of old releases |
| `--aligner` | exact-first | `exact-first` or `minimap2-2.17` |
| `--tag` | cs | alignment tag in the dictionary: `cs` or `md` |
| `--na_parents_are_one_family` | false | with `--satmut_attributes` and the preset of an earlier release: treat all oligos without a parent as related, as these releases did |

**Count**

| parameter | v2 | |
| --- | --- | --- |
| `--count_barcode_orientation` | 2 | 2: the counting reads start with the barcode; 1: with its reverse complement |
| `--count_barcode_offset` | 0 | bases before the barcode in the counting reads |
| `--legacy_stats` | false | old layout of the `.stats` file and column order of the `.counts` files |
| `--write_tags` | false | also write the old `.tag` file of every replicate (no preset sets this) |

**Model**

| parameter | v2 | |
| --- | --- | --- |
| `--method` | ss | normalisation: `ss` summit shift, `ssn` summit shift of the negative controls, `ro` remove outliers, `nc` negative controls, `mn` median of ratios |
| `--cutoff` | 0.01 | largest adjusted p-value of an active oligo |
| `--correction` | BH | correction for `--cutoff`: `BH` or `BF` |
| `--activity_fold` | 1 | smallest &#124;log2 fold change&#124; of an active oligo, in either direction, asked of the same oligo as `--cutoff`. `0` turns the floor off, as in every preset of an earlier release |
| `--ttest` | true | also test allelic skew with a paired t-test, for comparison with earlier results |
| `--glm` | true | test allelic skew with a negative binomial model |
| `--paired` | true | compare the two alleles within each replicate in that model, and add `_paired` to the file name, see [allelic skew](#allelic-skew) |
| `--glm_design` | interaction | terms of the model of earlier versions with `--paired false`: `interaction` or `nested`, which are the same in `v2`. `paired` is for presets that do not pair the alleles: it does, but leaves `_paired` out of the file name |
| `--glm_suffix` | emVAR_glm | part of the file name |
| `--ttest_suffix` | emVAR_ttest | part of the file name |

These are not part of a preset:

| parameter | default | |
| --- | --- | --- |
| `--neg_ctrl` | negCtrl | `project` of the negative controls in the attributes |
| `--pos_ctrl` | expCtrl | `project` of the positive controls |
| `--exclude` | | cell types to leave out, separated by commas |
| `--date` | day of the run | date in the file names, YYYYMMDD |
| `--normalization_offsets` | | recorded normalisation of an earlier run, see [MIGRATION.md](MIGRATION.md#reproducing-old-results) |
| `--plots` | true | draw the figures |

An option of an `mprasuite` command that is not listed here can be passed in a configuration file (`-c my.config`), for
example `process { withName: 'MATCH' { ext.args = '--cache-entries 60000000' } }`, which lets `match` remember twice as many
imperfect reads and takes up to 32 GB instead of 16.

### The linkers

A merged read consists of barcode, linker, oligo and end linker. `v2` aligns both linkers to it, with all of their bases. So they are found although some bases are wrong,
missing or too many:

* **The linker** may start anywhere up to 24 bases after its place, and up to a fifth of its bases may be wrong, 8 of 38. Other sequences do not come near that: in 41 million pieces of
  the oligos of three libraries, the best place for the linker always had nine errors or more. The oligo starts where the linker ends.
* **The end linker** closes the read. The oligo ends where it starts.
* **The barcode** is the first 20 bases of the read, as in the tag reads. One that is too short is completed with the first bases of the linker, in both. A read with fewer than 4 bases of its
  own before them has no barcode and is left out, unless errors in the linker hide this.

If that fails, `v2` looks for the ends of the linkers, as earlier versions did: the first bases (`--barcode_link`) at their place or up to two bases before and after it, with at most one
error, the last ones (`--oligo_link`) up to four bases from theirs, and `--end_oligo_link`. So a library whose linker is like ours only at its ends still works, but not all of its reads are used.

**A library with other linkers** needs `--linker` and `--end_linker`. If you know only how a linker starts, how it ends and how long it is, give these instead (`--barcode_link`,
`--oligo_link`, `--barcode_link_size`; `--end_oligo_link`, `--end_link_size`). Then only its ends are looked for, which leaves out more than ten times as many reads.

**Reads without a linker** are left out: 0.03% of the merged reads in OL26, 0.02% in OL31 and 0.03% in OL50. With `--missing_linker cut-by-position` they are kept and cut where the
linker should be. In our libraries this gives fewer than 0.02% more barcodes an oligo; it helps more if only the ends of the linker are known.

**Options that do not fit the reads.** `match` stops if fewer than 5% of the read pairs give a barcode and an oligo, and names the options that decide it. If most reads have the linker at another place, show
only its start, have none, or do not end with the end linker, they are used, but there is a warning in the report. The numbers are in `<id>.match.json`.

### Barcodes with a second oligo

A barcode belongs to one molecule, but some have reads of two oligos: a wrong base makes a read look like a similar oligo, or PCR joins the barcode of one molecule to the oligo of another. Such a
barcode is given to its main oligo, the one with the most reads, if no other oligo has too many. The limits are shares of the reads of the main oligo:

* `--max_second_share` (0.1) is the limit for any other oligo, and for reads that match none,
* `--max_similar_share` (0.3) for one that is similar to the main oligo, such as the other allele or another mutant of the same element. If both match perfectly, they are taken for two molecules, and the limit is that for any
  other oligo. "Perfectly" means that the barcode has at least one read without an error for each of them.

Two oligos are similar if at most 5% of their bases differ, 10 of 200 (`--similar_within`). In our libraries, the two oligos of a barcode nearly always differ in at most 10 bases or in more than 60.

A barcode with more reads of another oligo is a conflict (flag 1) and is not counted. **Lower limits let in less noise, higher ones keep more barcodes.** 0 for both accepts no second oligo at all. With as many reads as
the main one, a second oligo is always a conflict. If you raise `--max_second_share` above 0.3, it holds for similar oligos, too. One read against three is a share of 0.333, so 0.33 does not accept it, and 0.34 does.

How often the main oligo is the right one, by the RNA of the barcodes (OL50, K562, with standard errors):

| reads of the second oligo | similar, not both perfect | similar, both match perfectly | different |
| --- | --- | --- | --- |
| up to 10% of those of the main one | 100% ± 1% | 100% ± 0.3% | 100% ± 0.1% |
| 10% to 30% | 95% ± 5% | 98% ± 1% | 98.9% ± 0.2% |
| 30% to 50% | 97% ± 5% | 97% ± 3% | 86% ± 1% |
| 50% to 99% | too few | 58% ± 5% | 71% ± 1% |

What the limits give, compared with a tenth for all other oligos, which earlier releases had except in saturation mutagenesis:

| limits: any other oligo, similar ones | barcodes in OL26 | OL31 | OL50 | variants (per window) that lose over a fifth of their barcodes as conflicts, OL26 and OL31 |
| --- | --- | --- | --- | --- |
| 0 and 0 | -1.17% | -1.59% | -3.57% | 216, 569 |
| 0.1 and 0.1 | 20.19 million | 15.82 million | 89.00 million | 101, 286 |
| **0.1 and 0.3, the default** | +0.10% | +0.15% | +0.08% | 56, 210 |
| 0.1 and 0.5 | +0.13% | +0.21% | +0.11% | 34, 185 |
| 0.3 and 0.3 | +0.30% | +0.49% | +0.90% | 27, 73 |
| 0.3 and 0.5 | +0.33% | +0.56% | +0.93% | 13, 46 |

Of the added barcodes, 2% to 5% are on the wrong oligo, estimated from the table above. In OL50, 87% of the similar oligos with 10% to 30% of the reads match perfectly, as the main oligo does, so that the higher limit for
similar ones changes little there.

Most of the gain is in a few variants whose reads often look like the other allele, next to a run of one base for example. For these the RNA cannot tell which allele is right. Only the numbers speak for
the main allele: with these barcodes, the two alleles have about as similar numbers of barcodes as in other variants.

The report shows for every library how many barcodes have a second oligo, and how many reads it has. So one run is enough to see what other limits would change.

**In the presets of earlier releases** (`--legacy_method`) only a table of parents says which oligos are similar (`--satmut_attributes`, for saturation mutagenesis), and their limit is 0.5. `v2` does not need this table.

## Results

Every library has a directory below `--outdir`. The dictionary and the count tables end in `.gz` with the preset `v2` and
have no such ending with the others. `<id>` is the library, `<cell>` a cell type, `<date>` the day of the run.

    <id>/
      <id>.report.html                     summary of all steps, start here
      match/
        <id>.merged.match.enh.mapped.barcode.ct.parsed.gz
                                           dictionary: barcode, oligo, reads per oligo, reads, flag (0 one oligo, 1 several,
                                           2 not aligned), flag per oligo, error, CIGAR, tag, aligned positions; no header
        <id>.merged.match.enh.mapped.barcode.ct.plothist
                                           oligo, barcodes, reads
        <id>.merged.match.enh.mapped.barcode.ct.hist
                                           reads per barcode, barcodes with that many
        <id>.merged.match.enh.mapped.barcode.ct.hist.preseq, <id>.preseq.log
                                           with --preseq; no curve if there is too little to extrapolate from
        <id>.match_oligos.tsv.gz           barcodes of every oligo of the reference: all, with 2 and with 5 reads or more, how many of these show exactly
                                           the oligo, and if hardly any does, the commonest other sequence
        <id>.match.json                    what happened to the reads and barcodes, and the options
        qc/                                figures and their numbers; <id>.odd_oligos.tsv, see "Five checks"
      count/
        <id>.count.gz                      Barcode, Oligo, Error, CIGAR, tag, Aln_Start:Stop, one column per replicate
        <id>_<cell>.counts.gz              Barcode, Oligo, DNA replicates, replicates of the cell type
        <id>.oligo_counts.tsv.gz           reads per oligo and replicate
        <id>.oligo_barcodes.tsv.gz         barcodes seen per oligo and replicate
        <id>_condition.txt                 replicate, cell type
        <id>.stats, <id>.log               reads and barcodes of each replicate by dictionary flag
        <id>.count.json                    the same with more detail, and the options
        <replicate>.tag.gz                 with --write_tags
        barcodes/<replicate>.barcodes.tsv.gz, .json
                                           every barcode of a replicate with its reads, before the dictionary is applied
        qc/                                figures and their numbers
      model/
        results/<id>_<date>_counts.out     oligo counts
        results/<id>_<date>_<cell>_normalized_counts.out
        results/<id>_<cell>_<date>.out     activity of every oligo
        results/<id>_<cell>_emVAR_glm_paired_<date>.out, with --paired false ..._glm_<date>.out
                                           allelic skew of every variant, negative binomial model
        results/<id>_<cell>_emVAR_ttest_<date>.out
                                           allelic skew, t-test
        results/<id>_<cell>_<date>.bed     activity as a genome browser track
        plots/                             figures
        <id>.model.json                    options, normalisation, numbers of active oligos and skewed variants
        barcode/                           with --barcode_model
          results/<id>_<cell>_activity_barcode_<date>.out
                                           activity of every oligo from the barcode likelihood
          results/<id>_<cell>_emVAR_barcode_<date>.out
                                           allelic skew of every variant, with both random halves
          <id>.barcode_model.json          options, the two calibration factors and what they were measured on
      methods/                             with --mpralm or --mpranalyze
        <id>_<cell>_activity_methods.tsv   activity of every oligo by each method, side by side
        <id>_<cell>_skew_methods.tsv       allelic skew of every variant by each method
        <id>_<cell>.mpralm.activity.tsv, <id>_<cell>.mpralm.skew.tsv
        <id>_<cell>.mpranalyze.activity.tsv, <id>_<cell>.mpranalyze.skew.tsv
                                           what each package gives
        <id>.methods.json, .png, .pdf      how far the methods agree
    pipeline_info/
      run_<time>.json                      command, parameters and input files behind the results
      software_versions.yml
      trace_<time>.txt                     every task with the resources it asked for and used
      report_<time>.html, timeline_<time>.html

### Five checks

The report starts with a **QC Summary** table covering five automated checks. Each has an expected range, with **`PASS`** or **`CHECK`** badges marking whether the run is within range.

1. **Dictionary read yield:** Share of all read pairs that end up in a barcode with an oligo. A table further down says where the others are lost: they do not merge, have no
   linker, have too many errors, and so on. A low number points to a wrong option or an outdated oligo file.
2. **Within-barcode oligo agreement:** A barcode sits on one molecule. The first number gives pairwise read agreement (how often two reads of a barcode both name its main oligo), for all reads and for clear reads only (excluding reads with too many errors
   or ties across multiple oligos). The second is the share of multi-read barcodes with unanimous oligo agreement. These numbers fall if PCR joins pieces of
   different molecules. In saturation mutagenesis many reads fit two mutants equally well, so only clear-read agreement is judged. With legacy presets neither is judged because minimap2 2.17 does not distinguish ambiguous reads.
3. **Oligo & allele anomalies:** Averages hide problems affecting a subset of oligos. The check counts:
    * Oligos without any barcode.
    * Oligos with <20% exact-match barcodes (typically ≥75% match exactly). If >50% of barcodes (and >2 barcodes) share a single alternate sequence, the reference FASTA is likely
      wrong there. If barcodes show varied errors, the oligo is difficult to synthesize or sequence (often a long repeat). Only barcodes with ≥5 reads count here, and oligos with <10 such barcodes are not evaluated.
    * Variants with >2× allelic barcode imbalance between alleles ordered in equal amounts. Reads of one allele may be lost or misassigned. Requires `--attributes`; only barcodes with ≥2 reads
      count, and variants with <80 such barcodes are not evaluated.

   If most oligos or variants have too few barcodes, if there are only a few variants in a library of other oligos, or if an exceedance is within 2 SD of sampling variance in a small library, the number is shown without a verdict (`N/A`).
4. **Tag-to-dictionary match rate:** Share of reads in each DNA and RNA sample whose barcode maps to an oligo. If one sample is much lower than the others, it may be swapped or from another library. If all are low, the dictionary
   needs more reads, or the barcode is not where `count_barcode_offset` and `count_barcode_orientation` say.
5. **RNA–oligo mismatch upper bound:** Nearly every barcode of a highly active oligo produces substantial RNA. One with little RNA is either on the wrong oligo or carries a broken reporter. The check takes oligos with >8× the usual
   activity, counts barcodes with <1/8 of the usual RNA for their oligo, and divides that share by the share for random barcodes in their place. The result is an upper bound on misassigned barcodes (displayed as `>100%` when the ratio exceeds 1). A few percent is normal because of inactive reporters, and higher in cell types with low RNA complexity. Because all cell types share the same barcode dictionary, the lowest cell type sets the verdict. A cell type is not evaluated if it has fewer than 10
   highly active oligos or too little RNA for random barcodes to stand out. Only this check catches barcodes misassigned to the wrong oligos when the dictionary itself looks clean. It cannot detect swaps between alleles of similar activity.

`match/qc/<id>.odd_oligos.tsv` lists the oligos of check 3, one per line:

| column | |
| --- | --- |
| `oligo`, `why` | name and reason |
| `barcodes`, `barcodes_2_reads`, `barcodes_5_reads` | its barcodes: all, with at least two reads, and with at least five |
| `exact` | how many of those with five reads or more show the exact sequence |
| `other_sequence`, `other_barcodes` | if fewer than a fifth do: the commonest other sequence, and how many show it. `:50*gc:149 1:200` means that they start at base 1 of the oligo and cover 200 of its bases: 50 agree, then there is a C instead of a G, and the other 149 agree. `+a` is an additional A, `-a` a missing one |
| `other_allele`, `other_allele_barcodes_2_reads` | for uneven alleles: the one with more barcodes |

`match/<id>.match_oligos.tsv.gz` has the same numbers for all oligos.

These checks look at one run. [Five more measures](TESTING.md#comparing-two-pipelines) compare it with an earlier result of the same reads.

What `v2` gives for three libraries, and for OL26 with a failure that we planted into its reads, its oligo file, or its dictionary:

| | OL26 | OL31 | OL50 (saturation mutagenesis) | normal | planted failure |
| --- | --- | --- | --- | --- | --- |
| 1. Read pairs in a barcode with an oligo | 89.4% | 92.1% | 89.4% | at least 85% | 81.0% if a tenth of the variants is missing in the oligo file |
| 2. Two reads name the main oligo | 99.0% | 98.4% | 74.1% | | 80.2% if PCR has joined barcodes to wrong oligos, in a tenth of the read pairs |
| The same without unclear reads | 99.7% | 99.5% | 98.9% | at least 95% | 82.1% in this case |
| All reads name the main oligo | 94.2% | 91.1% | 27.3% | | 29.2% in this case |
| 3. Oligos without a barcode | 0.1% | 0.2% | 0.2% | at most 2% | |
| Oligos with fewer than a fifth of the barcodes exact | 1.4% | 1.0% | 0.0% | at most 2% | |
| Uneven variants | 1.4% | 1.2% | 6.9% of 275, too few to judge | at most 2.5% | 5.3% if one oligo in 50 has a wrong base in the oligo file |
| 4. Tag reads with an oligo, lowest sample | 89.1% | 89.3% | 86.6% | at least 85% | less than 1% in a sample of another library |
| 5. Barcodes on wrong oligos, at most, lowest cell type | 3.8% | 7.5% | 2.6% | at most 10% | 12.4% if a tenth of the barcodes is on random oligos |

The ranges come from these numbers, and should be looked at again when there are more libraries. The checks do not stop a run.

### Activity

The columns are listed here; [STATISTICS.md](STATISTICS.md) describes the test behind each of them in detail, and how `mpralm` and
`MPRAnalyze` answer the same questions.

`<id>_<cell>_<date>.out` has one row per oligo: the columns of the attributes, then

| column | |
| --- | --- |
| `ctrl_exp` | which control the oligo is, otherwise its project |
| `DNA_mean` | mean of the DNA replicates, raw reads |
| `ctrl_mean`, `exp_mean` | mean of the DNA and of the RNA replicates after normalisation |
| `log2FoldChange`, `lfcSE` | activity, log2 of RNA over DNA, and its standard error |
| `stat`, `pvalue`, `padj` | their ratio, its p-value, and that adjusted for the number of oligos (Benjamini-Hochberg) |
| `log2FoldChange_holdout`, `lfcSE_holdout`, `pvalue_holdout`, `padj_holdout` | how much the activity depends on single barcodes, see [below](#how-much-a-result-depends-on-single-barcodes) |

Zero is the most frequent activity in the library, not that of the negative controls. If most oligos are active, as in saturation
mutagenesis, normalise with `--method ssn`; the summary warns if the controls are far from zero. An oligo without reads in DNA or
RNA has no activity, NA.

`padj` says whether an oligo differs from zero at all. Tests with hundreds of barcodes find even changes of 15%, which many
negative controls have too, so an oligo must also reach `--activity_fold`, two-fold by default, in either direction. In the fourteen
datasets measured, the p-value alone calls 0.4% to 55% of the negative controls active; with the floor it is 0.0% to 6.1%, and the share
of positive controls called falls only from a median of 93% to 84%. The summary reports `negative_controls_active` for every cell type,
and the run warns if more than a tenth of them are active: **look at that number for your own library** before trusting either threshold.
`--activity_fold 0` turns the floor off, which is what the presets of earlier releases do.

### Allelic skew

`<id>_<cell>_emVAR_glm_paired_<date>.out` has one row per variant with an oligo for each allele. `A` is the reference allele and `B` the
alternative one.

| column | |
| --- | --- |
| `ID` to `haplotype` | from the attributes of the reference oligo |
| `A_Ctrl_Mean`, `A_Exp_Mean`, `A_log2FC`, `A_log2FC_SE` | as `ctrl_mean`, `exp_mean`, `log2FoldChange`, `lfcSE` in the activity table; `B_...` for the other allele |
| `A_logP`, `A_logPadj_BH`, `A_logPadj_BF` | -log10 of the p-value of the activity, and adjusted after Benjamini-Hochberg or Bonferroni |
| `Log2Skew`, `Skew_SE`, `skewStat` | activity of the alternative minus that of the reference allele, standard error, ratio |
| `Skew_logP`, `Skew_logFDR` | -log10 of the p-value, and adjusted for all variants |
| `Skew_logFDR_act` | adjusted for the variants of which at least one allele is active; NA for the others. `variants_with_active_allele` in the summary is their number |
| `Log2Skew_holdout`, `Skew_SE_holdout`, `Skew_logP_holdout`, `Skew_logFDR_holdout` | how much the skew depends on single barcodes, see the next section |

**A variant is called if both `Skew_logFDR_act` and `Skew_logFDR_holdout` are at least 1**, an FDR of 10%. The first says that the replicates agree on the skew, the second that it does not
hang on a few barcodes. With the first alone, which was the rule so far, up to half of the calls in OL26 are wrong, see the next section. NA in `Log2Skew` means that an allele has no reads in DNA or RNA.

The two alleles are compared within each replicate. They were measured in the same tube, so this removes noise that both share. DNA replicates are not paired with
RNA replicates, and their numbers may differ. `--paired false` compares the alleles as independent samples.

The t-test table has `LogSkew_SE` instead of `Skew_SE`, and no `skewStat` or hold-out. Its p-values do not see the noise of the DNA, although `LogSkew_SE`, the error of
the difference of the two activities, covers it. It needs a mean of 10 normalised reads for each allele.

[STATISTICS.md](STATISTICS.md#variant-effect-the-negative-binomial-glm) has the design of each test, why the estimate and the error come from different fits, and which
rows each FDR is adjusted over.

### How much a result depends on single barcodes

All p-values and errors above come from the same test for every oligo and variant: how much the replicates differ. Replicates cannot show everything. They are made from
the same plasmid pool and share its barcodes, and every allele has barcodes of its own. If one allele happens to have a few very strong ones, the skew looks the same in every
replicate, and certain.

So the model also leaves out each barcode in turn. This does not change the test. It goes to columns of its own:

| activity | allelic skew | |
| --- | --- | --- |
| `log2FoldChange_holdout` | `Log2Skew_holdout` | the value without the barcode that it depends on most: the closest to 0, or furthest on the other side of it |
| `lfcSE_holdout` | `Skew_SE_holdout` | the standard error that follows from leaving out one barcode at a time (jackknife) |
| `pvalue_holdout` | `Skew_logP_holdout` | the p-value with this error; for the skew its -log10. A few barcodes with most of the reads count for as few as they are (Student's t) |
| `padj_holdout` | `Skew_logFDR_holdout` | the same, adjusted for all oligos or variants (Benjamini-Hochberg) |

The summary, the report and the figures say how many results are *supported by the barcodes*: those that reach the same FDR with the hold-out p-values, too. For an active oligo this is `--cutoff`.

**Why both.** To see how many calls would be there without any skew, the barcodes of every variant can be shuffled between its two alleles. In the ten cell types of OL26 and OL31, that gives 32% to 57% as
many calls as the real data, if only the replicates decide. Of the calls that the barcodes support, it gives 4% to 11%. These are upper limits for the share of false calls.
[COMPATIBILITY.md](COMPATIBILITY.md#variant-effects) and [METHODS.md](METHODS.md) have more evidence.

**What it costs.** The support is strict. In OL26, OL41 and OL42, at least 23% to 36% of the calls without it are real, too. Use the supported calls to choose variants for further experiments. To compare groups of variants, or
to look for variants that may have an effect, take all calls and say how many of them the barcodes support.

**Do not use the hold-out alone.** It looks at the sums over all replicates, and does not notice if they disagree: an allele that has RNA reads in one replicate only can have a tiny hold-out p-value.

What the columns say about a single variant:

* `Log2Skew_holdout` shows if one barcode dominates. If the skew is 1.0, and 0.1 without its most important barcode, it rests on that one. If it is 0.9, no single barcode decides, but with
  a handful of barcodes the skew can still be chance. Only the p-value takes their number into account.
* The columns are NA if nothing is known: one barcode has all reads of an allele, or the two or three that there are have the same counts. They are empty if the counts are given by oligo, or with the presets of
  earlier releases.

### Other methods

With `--mpralm` and `--mpranalyze`, the pipeline also analyses the counts with the R packages
[mpra](https://bioconductor.org/packages/mpra) (mpralm) and [MPRAnalyze](https://bioconductor.org/packages/MPRAnalyze). They get the oligos, variants,
replicates and size factors of the model, so that an activity of 0 means the same everywhere. Each runs in a container or conda environment
of its own.

Compare the effects first: the methods agree on them. Neither method leaves out barcodes to see what depends on them. With the barcodes of OL26 shuffled between the alleles, so that no variant has a skew, mpralm still
calls 21% to 54% as many emVars as in the real data, and MPRAnalyze 24% to 64%. Of the calls of `v2` that the barcodes support it is 6% to 9%.
[METHODS.md](METHODS.md) has the reasons, the set-up of both methods, and a comparison with the pipeline MPRAsnakeflow.

In `<id>_<cell>_activity_methods.tsv` and `<id>_<cell>_skew_methods.tsv`, every method has the columns `<method>_log2` (activity or skew),
`_se` (standard error; MPRAnalyze gives none), `_p`, and `_FDR` (Benjamini-Hochberg over all tests of the method). `called_by` lists the methods with
an FDR of at most `--cutoff` for activity and 0.1 for skew.

An *emVar* is a variant with a significant skew of which at least one allele is active. The skew table has a column for this, `<method>_FDR_act`: the FDR among the variants with an active
allele, both by the tests of the method itself, like `Skew_logFDR_act` in the table of the model. Variants with a value of at most 0.1 are emVars, and those without an active allele are NA.
`MPRAmodel_p_holdout` and `MPRAmodel_FDR_holdout` are the hold-out p-value of the model and its FDR over all variants, up to 0.1 for those that the barcodes support. `<id>.methods.json`, the figure `<id>.methods.png` and the report have the number of
emVars of each method, and how many of them the barcodes support.

MPRAnalyze takes most of the time: about one CPU second per variant, or a quarter of an hour with 32 CPUs for each cell type of a library
with 27,000 variants.

### The barcode model

`--barcode_model` adds a second, much slower analysis that works from a likelihood for every single barcode rather than from the counts summed
over an oligo. [STATISTICS.md](STATISTICS.md#the-barcode-model) describes it and what it is worth; in short it gives effect sizes a fifth to a
quarter more precise in active elements, p-values that are calibrated on the dataset itself, and bounded influence for a dominant barcode, and it
does **not** rank functional variants much better. It is off by default, and no default of the model step changes when it is on.

It needs three things. Barcode-level counts: the table with `Barcode` and `Oligo` columns that the count step writes, not the oligo-level one. A
dictionary, which the pipeline passes on automatically when it has one; without it every barcode goes into a single class and the model says so in
a warning, costing the accuracy that comes from knowing which barcodes are thin. And numba, which is not installed with the package:

    pip install 'mprasuite[barcode-model]'     # or: conda install -c conda-forge numba

The cost is the learning of the noise, which is hours of CPU for the first cell type of a library. It is cached in the process's `fits/` directory
and keyed by library, so the plasmid half is learned once and every later cell type reuses it; fitting every oligo and variant afterwards is a
couple of minutes even for 14 million barcodes. The process has its own resource label, `process_barcode_model` in `conf/base.config`, asking for
32 CPUs and 24 hours; raise `time` there for a very large library.

Results go to `results/<id>_<cell>_emVAR_barcode_<date>.out` and `<id>_<cell>_activity_barcode_<date>.out`, with `<id>.barcode_model.json`
beside them. The variant table carries the same column names as the model's own, so the two can be compared directly, with three differences:

* There are no `_holdout` columns. A hold-out asks what a skew does without its most important barcode; the barcode model answers that inside the
  likelihood instead, by giving every barcode a learned chance of sitting on the wrong oligo and an effect of its own. Its two random halves are
  reported as `Log2Skew_half0` and `Log2Skew_half1`, which is a different question and is named differently on purpose.
* `plasmid_difference` is the difference in abundance between the two alleles' barcodes. The model assumes the two are nearly equally abundant,
  which is where most of its precision comes from and is also the one assumption that can hurt: for a variant whose pools really differ by 0.3 log2
  or more the p-value is too small. This column is how such variants are found.
* With `--barcode_model_prior`, `Log2Skew_shrunk` and its standard error, `Skew_lfdr` (the chance there is no skew at all), `Skew_lfsr` (the chance
  the sign is wrong) and `Skew_below25`/`Skew_below50`. These are for estimation only: the p-values stay the likelihood-ratio ones, so that the same
  test is applied to every variant.

The summary reports both calibration factors, which are measured on the dataset and not assumed: the self-test factor by activity, and the variance
between replicates. Read them. A self-test factor far from 1, or a `dictionary_hits` well under 1, means the model is describing the data badly.

### Stability

These names are stable: a release that changes them says so. Intermediate files stay in the work directory, by default
`work/`, which `-resume` needs. Delete it when the results are final.

## Resources

| label | tasks | CPUs | memory | time |
| --- | --- | --- | --- | --- |
| `process_high` | `MATCH`, `MPRANALYZE` | 32 | 64 GB | 8 h |
| `process_medium` | `COUNT_COMPILE`, `MODEL`, `EXPORT_COUNTS` | 8 | 24 GB | 4 h |
| `process_low` | `COUNT_BARCODES`, one per replicate and all in parallel | 4 | 4 GB | 2 h |
| `process_single` | `QC_MATCH`, `QC_COUNT`, `PRESEQ`, `MPRALM`, `COMPARE_METHODS`, `REPORT` | 1 | 4 GB | 1 h |

A task that is killed for exceeding its memory or time is repeated twice at most, with two and then three times as much.
Any other failure stops the run once the tasks that are already running have finished.

These defaults have room for the largest library so far. Measured on nodes with two Xeon Gold 6150 (2017):

| task | OL31, 291 million read pairs | OL50, 1.65 billion read pairs |
| --- | --- | --- |
| `MATCH`, `v2` | 13 min with 32 CPUs, 18 GB | 23 min with 72 CPUs of a Xeon Gold 6342 (2021), 33 GB |
| `MATCH`, `encode-*` | 35 min with 32 CPUs, 16 GB | 71 min with 72 CPUs of a Xeon Gold 6342 |
| `COUNT_BARCODES` | 12 to 22 s, 0.4 GB | up to 5 min, 1.3 GB |
| `COUNT_COMPILE` | 22 s, 1.5 GB | 74 s, 9.3 GB |
| `MODEL`, one cell type | 32 s, 2.3 GB | 2 min, 4.5 GB; the counts of another cell type add 2.4 GB |
| `QC_MATCH` | 5 s, 0.3 GB | 9 s, 0.6 GB |
| all others | less than 5 s, 0.2 GB | |

Matching takes nearly all of the time: 6.5 of 6.7 CPU hours for OL31, whose run lasted 15 minutes and left 1.6 GB in the work
directory. It kept 32 CPUs busy. With many more, the limit is that each FASTQ file is decompressed by a single CPU; more lanes
help then, not more CPUs.

SLURM's own figure for memory (`MaxRSS`) can be much higher than `peak_rss` in the trace, because it includes the parts of the
FASTQ files that the system keeps in memory. They are given up when a task needs the space.

**A smaller machine.** Nextflow refuses a task that asks for more than the machine has. State its size, and requests are
cut down to it. Put this in a file and add `-c my.config`:

    process.resourceLimits = [cpus: 16, memory: 60.GB, time: 48.h]

**A larger library.** Compare the columns `memory` and `peak_rss`, and `time` and `realtime`, of `trace_<time>.txt`, then
change what needs it:

    process {
        withLabel: 'process_high' {
            cpus   = 64
            memory = 128.GB
        }
        withName: 'COUNT_COMPILE' {
            memory = 48.GB
        }
    }

**A SLURM cluster.** `-profile slurm` submits every task as a job. If the cluster is too busy to answer, Nextflow submits a task
again, which can start it twice; this does no harm. Partition, account and limits depend on the cluster:

    process.queue = 'compute'
    process.clusterOptions = '--account=mylab'
    process.resourceLimits = [cpus: 64, memory: 500.GB, time: 72.h]

### Sumner2

`-profile sumner` holds these settings for the SLURM cluster of The Jackson Laboratory: partition `compute`, QoS `batch`,
at most 72 CPUs, 738 GB and 3 days per task, and the work directory in `/flashscratch/$USER/mprasuite/work`. Nextflow has to
run in a job as well, because the login nodes do not see `/flashscratch`:

    #!/bin/bash
    #SBATCH --partition=compute --qos=batch --time=3-00:00:00 --cpus-per-task=2 --mem=8G
    module load apptainer
    nextflow run /path/to/MPRASuite/main.nf -profile sumner,apptainer -with-apptainer /path/to/mprasuite.sif \
        --input samplesheet.csv --reference oligos.fa.gz --attributes OL111.attributes --outdir results -resume

Submit it from the directory of the project, not from `/flashscratch`: Nextflow keeps the record that `-resume` needs in
`.nextflow/` there, and scratch files are deleted after about ten days.

## Tests

    nf-test test                    # the workflow: with a stand-in for mprasuite, as stub runs, and with the real commands
    pytest tests/nextflow           # schema, presets, commands and this page agree
    nextflow run main.nf -stub ...  # any command without doing the work: checks inputs and shows the tasks

`tests/nextflow/commands.nf.test` compares the results of whole runs with those of the original code. It needs the compiled module
in the source tree, which `scripts/dev-build.sh` puts there.
