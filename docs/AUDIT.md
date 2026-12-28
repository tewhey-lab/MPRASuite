# Audit of the previous pipeline

Every step of the Cromwell/WDL, Perl and R pipeline was read, run on small inputs that isolate one behaviour at a time, and
checked against the released ENCODE files. Every finding was then tested again by somebody who had not made it. This page lists
what was wrong, whether it touched released data, and what version 2 does. "Old" means the releases up to and including the development version of November 2025; where only some of
them are affected, they are named.

The presets described in [COMPATIBILITY.md](COMPATIBILITY.md) keep the old methods, but leave out the errors, except for those that belong to
the method itself, which are listed there under "Problems that the presets keep". `--reproduce_errors` puts back the errors that results
depend on. Launcher and workflow errors are never repeated.

## Errors that touched released results

| what happened | where | effect | version 2 |
| --- | --- | --- | --- |
| Oligos contained in a longer oligo shared its reads at random, and the barcodes were then discarded as ambiguous | 36 oligos in OL26, 141 in OL31 | median of 28 instead of about 350 barcodes per oligo in OL26, 34 instead of 258 in OL31; very wide errors in the activity tables | the oligo that is closest over its whole length wins; median 263 in OL26, 369 in OL31 |
| In saturation mutagenesis, minimap2 looked at only 6 of about 600 near-identical oligos | OL50, positions near the ends of each element | reads of the unmutated parent and of end positions reported as other mutants; at positions 1 and 200, about a third of the barcodes really carry the parent sequence | all relatives are compared; in simulated data wrong barcodes among mutants fall from 5.8% to 0.2% |
| A read without the barcode linker was rejected and also kept, cut at the position found in the read before it | OL26, OL31 (releases up to 1.0) | about 1% of reads; mostly harmless, because the position is nearly always the same, but the result depends on the order of the reads | the linker is found by all of its bases; reads without one are rejected |
| Barcodes of 21 or 22 bases were stored without their first bases, but counted by their first 20 | all libraries | 0.4 to 0.6% of dictionary reads and of tag reads could never be counted | first 20 bases in both steps |
| Reads that fit two alleles equally well were assigned by a hash of the read name | all libraries | about 0.1% of the barcodes of a ref/alt library | reported as ambiguous |
| Oligos without a parent were treated as mutants of one parent | OL50 (release 1.0.2) | about a thousand barcodes of control oligos | each is its own family |
| Variants on alternative haplotypes were left out of both tests for allelic skew | 440 variants per cell type in OL26, 3,326 in OL31; 227 and 2,649 of them are pairs of oligos that no other row shows | missing from the released variant tables; the activity of their oligos is there | tested |
| Nothing showed that some skews rest on a single barcode, or on chance differences between the barcodes of the two alleles | OL26, OL31 | a third to a half of the calls in OL26 may be false: so many would be there without any skew. In a quarter of them, one barcode has more than a tenth of the RNA of an allele | new columns for what is left without each barcode. Two fifths of the calls are supported by them: of these, 97% have the same direction in another library, of the others 63%, of variants never called 54%, see [COMPATIBILITY.md](COMPATIBILITY.md#variant-effects) |
| Oligos without a single RNA read could get a fold change of a millionth, and be "active" | OL31: 8 to 26 oligos per cell type | where the regression failed, a general optimiser ran off to extreme values with small errors | no fold change without reads |

## Matching: from reads to the dictionary

### Results

* **Thread order decided results.** FLASH2 with several threads writes reads in the order in which threads finish. Together
  with the linker position carried from read to read, the same input gave a different dictionary each time: two runs of the
  lab on OL26 differ in 0.04% of the barcodes. Fixed in the development version, where such reads are rejected.
* **Read names decided results.** minimap2 breaks ties by a hash of the read name and of the position of the oligo in the
  reference. Renaming reads or sorting the FASTA changed 2.5% of placements, mostly of poor reads.
* **Order of names.** The oligos of an ambiguous barcode were printed in Perl's random hash order, so that no two dictionaries
  were ever identical as files.
* **Locale.** The sort before counting followed the language settings of whoever submitted the job (in the containers used
  until 2024), and with it which of several equally good alignments was shown.
* **Uncalled bases.** A barcode with an N became a separate barcode. They are 0.8% of the barcodes in the OL26 dictionary and 1.2%
  in OL31, nearly all with a single read.
* **Linker.** Only the first six of its 38 bases were looked for, within two bases of their place. An error there was taken for a missing linker, in 1.2% of the
  merged reads of OL26, 1.0% in OL31 and 1.6% in OL50. Version 2 aligns the whole linker, and does not find one in 0.03%, 0.02% and 0.03%. This gives 0.4%, 0.5% and 1.0% more
  barcodes with an oligo than the first six bases with one error allowed. By the RNA they are on the right ones (102% ± 2%, tested in the barcodes of OL26 that start with AC).
* **A fixed limit for a second oligo.** A barcode was dropped if another oligo had more than a tenth of the reads of its main one. That is strict: by the RNA, the main oligo is still the right one in 95% to 99% of the
  barcodes where the other one has 10% to 30%. Few barcodes are lost, 0.4% in OL26 and 0.8% in OL31, but in some variants most of them, for example three quarters at 19:46182741:G:GA, where reads of one allele often look like the other.
  In version 2 a similar oligo, such as the other allele, may have up to 30%, unless both match perfectly, and both limits are [options](USAGE.md#barcodes-with-a-second-oligo).
* **Start of the oligo.** If the last linker bases were misread, the oligo started four bases early and carried an error of
  2% that was not its own (0.5% of reads).
* **Chimeric reads** counted twice, once for each oligo they touch.
* **Wrong ends counted twice.** If the last 8 of 200 bases of a read are wrong, they are clipped from the read and missing from the
  oligo. Both were added up, so that the error was 8% instead of 4%, and above 5% a read is rejected. In OL26, 948 barcodes failed only
  for this reason, in OL31 473. A chimeric read could have an error above 100%.
* **Last barcode.** The last read of the file was counted with the alignment of the read before it.
* **Overlaps.** For fragments shorter than the reads, FLASH2 compares base qualities of the wrong positions. Negligible for
  2×150 reads of 200-base oligos, but it affects every read pair of a 2×300 run.

### Input that failed silently

* **Read headers** needed exactly two words. With SRA downloads and older formats (`name/1`, `name#0/1`) the dictionary was empty
  or had a single row, and the run stopped later with an unrelated message.
* **Lanes** listed in a different order for read 1 and read 2 were paired wrongly; 0.4% of the reads then overlapped and the
  run finished normally. Sorting ENCODE accessions does exactly this to OL31. Version 2 compares the names of every pair.
* **A missing lane, or a plain file after a gzipped one,** was ignored.
* **An end linker of 18 bases or more** was not removed.
* **`barcode_offset`** counted from 0 in the documentation and from 1 in the code (development version).
* **Commas in oligo names** cut the name short, which can merge two alleles. Version 2 refuses such a reference.
* **Incomplete attribute files** made unrelated oligos count as mutants of one parent. Version 2 names the missing oligos.
* **A full disk or a killed minimap2** could leave a truncated file that later steps accepted.

### Workflow

* The saturation-mutagenesis branch never finished: its output was not connected to the later steps. The OL50 dictionary must
  have been collected by hand.
* The finished dictionary was delivered only if the quality plots succeeded. They failed for libraries without a single
  conflicting or failing barcode, and when `preseq` could not extrapolate, which is the case for very well sequenced libraries.
* The JSON template sets `read_b_number`, which the workflow had renamed. Cromwell ignored it, so that the orientation could
  not be changed as documented.
* The comment "use the same orientation as in MPRAmatch" in the counting workflow is wrong. Following it gives no counts.
* The plots counted barcodes before conflicts were resolved: an OL50 library looks half as good as it is.

### Speed

Measured on OL26, 330 million read pairs:

| old step | cost | reason | version 2 |
| --- | --- | --- | --- |
| minimap2 | 42 CPU-hours | every read aligned to all oligos that share a 10-mer | 57% of reads are found by exact lookup, and repeated sequences are aligned once |
| gzip of the extracted oligos | about 4 hours, one thread | default compression of a file read once | no intermediate files |
| SAM2MPRA | about 2.5 hours, one thread | text parsing in Perl, two debugging lines per read | alignments are used in memory |
| Ct_seq, parse_map, pull_barcodes, sort | about 2 hours, one thread each | each writes a copy of all reads | one table of barcodes, filled by all threads |
| disk | about 0.6 TB | seven copies of the reads as text | none |

Whole step, on one node with 72 CPUs:

| library | read pairs | old | version 2 |
| --- | --- | --- | --- |
| OL26 | 330 million | about 49 CPU-hours, 7 to 10 hours in all | 4.4 CPU-hours, 7 minutes, 23 GB |
| OL31 | 291 million | | 5.0 CPU-hours, 5 minutes, 19 GB |
| OL50, saturation mutagenesis | 1,651 million | about 13,000 CPU-hours (extrapolated) | 8.4 CPU-hours, 23 minutes, 32 GB |

The presets with the old aligner take 17 minutes for OL26 and 15 for OL31.

## Counting: from tag reads to count tables

### Data loss

* **FASTQ files could be emptied.** The launcher merged lanes with `cat ... > inputs/<sample>.fastq.gz`. If the accession table
  listed that very file, as it easily does on a second run, the shell emptied it before `cat` read it. Version 2 never writes
  to its inputs and does not merge files.
* **A missing lane** was skipped with one line in a log, and the run finished with part of the reads. A lane listed twice was
  counted twice.
* **A full disk or a truncated dictionary** went unnoticed by the Perl scripts: they ended normally with a short file.

### Results

* **Barcodes of more than 20 bases** were never counted, see the table at the top. This loses reads of plasmid and RNA alike, so it
  does not bias activities.
* **`barcode_orientation`** set as the comments advise reverse-complements the tag reads, so that nothing matches.
* **A barcode offset** could be set for matching but not for counting (development version).
* **Seven settings of a custom JSON file**, among them the path of the dictionary, were silently replaced by the launcher.
* **Total matched reads** in the `.stats` file is 3 too high in every row (`sum+=3`), its project column is empty or a number,
  and in release 1.0.0 the whole file is wrong.
* **Row order** of `.tag`, `.count` and `.counts` was random. Version 2 sorts by barcode.
* **Barcodes never seen** in a cell type make up 3 to 11% of the rows of the released per-cell-type tables, because all cell types
  share one list. `v2` lists a barcode only where it was seen; the other presets keep the old list.

### Crashes after hours of work

* Sample names with `-`, or starting with a digit, such as `K562-r1` or `293T_r1`.
* A sample without a single conflicting, failing or unknown barcode, because a script expected exactly seven log lines.
* A project name with a dot.
* No sample labelled exactly `DNA`.
* An accession table with spaces instead of tabs, as the README showed it, or with the lanes of a sample not next to each other.
* One bad last row in the dictionary.

Version 2 reads the sample sheet before anything else and reports every problem at once.

### Quality plots

The histograms of counts left out the top 20% of the oligos, and the red line marked 10 where the title spoke of 20.

### Speed

| old step | cost | reason | version 2 |
| --- | --- | --- | --- |
| reading barcodes | 8 to 12 s per million reads | a Biopython record for every read, to take 20 characters | 0.5 s per million reads |
| looking them up | 1 kB of memory per barcode and sample, all samples at once | Perl hashes; the dictionary is read again for every sample | the dictionary is read once |
| joining samples | about 30 GB for OL26 | five text columns kept per barcode | sorted lists joined piece by piece |
| quality control | a fifth of the run time | the whole table is summed again for every cell type and replicate | uses the sums per oligo |
| disk | 83 to 90% of the output | a line per read, never used again | not written |

## Modelling: activity

### Results

* **The zero point is rounded.** The normalisation shifts activities so that most oligos have none. It read this shift from a
  grid of 512 points between the smallest and the largest value. One oligo without plasmid counts can have a log2 fold change
  of -20, which stretches the grid, so that its steps were 0.03 to 0.06. All activities of a cell type are off by up to half a
  step. Version 2 searches the maximum itself, and leaves out oligos whose fit failed. The skew of a variant is not affected, but
  which variants have an active allele is, and with it the FDR among them: 146 calls in OL31 K562.
* **Many negative controls count as active.** In the released files, an adjusted p-value below 0.01 is reached by 19 to 50% of
  the negative controls in OL26, 0.2 to 23% in OL31 and 24 to 28% in OL50. In version 2, whose errors are smaller, it is 3 to 54% in OL26 and 1
  to 35% in OL31, and most of these are supported by their barcodes. The test asks whether an oligo differs from the bulk of the library at all, and
  with hundreds of barcodes it sees changes as small as 15%. **This is a property of the question, not an error.** Use an effect size as well when
  selecting active oligos: with at least a two-fold change, the shares are at most 7% in OL26 and OL31.
* **Results depend on the processor.** Oligos for which the regression fails go to a general optimiser, whose end point depends
  on the linear algebra library's choice for the CPU. Through the grid described above, one such oligo moves all others in the
  eighth digit. Version 2 gives the same digits on every processor, and lists these oligos in `<library>.model.json`.
* **`upDisp=F`** wrote normalised counts but fold changes without normalisation.
* **Method `ro`** took its reference oligos from the last cell type in the alphabet. `v2` uses oligos inactive in all of them.
* **Noisy DNA.** The dispersion was estimated from the RNA replicates and used for the DNA as well. Plasmid varies less, which made the errors too large.
  Genomic DNA of lentiviral assays can vary more, and then a quarter of the inactive oligos have p < 0.05. In version 2, RNA and DNA have a dispersion of
  their own.
* **Which oligos are negative controls** depended on whether any oligo of the table belongs to two projects: labels were then
  compared by substring instead of as a whole.
* **One oligo with contradicting attributes** was accepted and doubled its rows. **A missing count** in one sample removed the
  barcode from all samples. **Oligos without attributes** disappeared from the results without a word. Version 2 reports or
  refuses all three.
* **The `.bed` file** had no coordinates.

### Crashes

* **The image recommended in the README could not finish a run.** Two conditions that R 4.1 accepted are errors in R 4.2 and later.
* **The scripts named in the README did not exist**, and the template passed the text "proj_options" instead of the options, so
  that for example `paired=T` had no effect.
* **`exclList`** stopped the run at the end, and the excluded cell types took part in the fit until then.
* **Paired mode** with more plasmid than RNA replicates stopped, or left out the wrong plasmid replicates.
* **Method `nc`** stopped if a negative control had no counts.
* A cell type with a single replicate, a misspelt control label, sample names with `-`, or a missing attribute column stopped
  the run after the fits. Version 2 checks before it computes.

### Speed

| old step | cost | reason | version 2 |
| --- | --- | --- | --- |
| reading barcode counts into R | most of the memory (120 GB requested) | the model needs only sums per oligo | the counting step writes them |
| expanding `(A;B)` oligos | 50 minutes per cell type for OL50 | the table is copied once per group | one step |
| fits | 14 to 27 minutes for OL26 | one oligo at a time, all samples for every cell type | all oligos in parallel; the joint fit of OL26 takes 1.2 s on 16 CPUs |

## Modelling: allelic skew

### Results

* **Nothing showed how much depends on single barcodes.** Barcodes affect the counts, every allele has its own, and all replicates share them. A
  chance difference between two sets of barcodes therefore repeats in every replicate and looks like skew. When the barcodes of
  single oligos are split at random into two halves, a test from replicates finds thousands of "variants" in OL26 K562 at an FDR of 10%.
  Version 2 also leaves out each barcode in turn, and reports what is left of the skew, and how certain it is then, next to the test. By the
  p-values that follow from this, none of these halves differ. [COMPATIBILITY.md](COMPATIBILITY.md#variant-effects) has the evidence, also from variants that were tested in two libraries.
* **One dispersion for plasmid and RNA.** RNA replicates vary more. With as many RNA as plasmid replicates the two mistakes nearly
  cancel. With fewer, too much is called: with five plasmid and two RNA replicates, one in four to six variants without effect has
  p < 0.05. Version 2 fits the two separately.
* **Paired models and missing reads.** If an allele has no reads in some replicates, the skew of the paired model is far from the
  difference between the activities shown in the same row: by more than twofold for 4% of the variants in OL31 HepG2. Version 2 reports
  the difference, and takes only its error from the paired model.
* **Alleles were not paired by default.** They are measured in the same replicates, so version 2 compares them within each. This finds 9% more variants in OL26
  and 22% more in OL31. `--paired false` treats them as independent samples. The released OL26 and OL31 files were made with pairing.
* **Skew shared by most variants was removed** by the GLM since release 1.0.4.0 (December 2022), unless `paired` was set. It
  estimated the sequencing depth of each allele, as if the alleles of a sample were two samples. In a library of motif knock-outs,
  where most changes act in one direction, true effects shrink, and unaffected variants become significant: 149 of 150 in a test. In
  libraries of GWAS variants the shift is below 0.01. Version 2 uses the depth of the sample for both alleles.
* **Variants on alternative haplotypes** share SNP, window, strand and the haplotype name `alt`, once for each haplotype. Only keys
  with exactly one pair of oligos were tested, and all others were dropped without a message. Version 2 uses the rest of the
  oligo ID to tell the haplotypes apart, and reports variants it still cannot pair.
* **t-test p-values could end up on the wrong variants.** They were computed in one sort order and pasted onto a table in another.
  The two agree in the lab's containers and with the usual names. They differ in the C locale (servers, conda), and when windows
  are numbers. **In the version used from 9 June to 18 July 2022, nearly all rows of the t-test tables show the values of another
  variant. Tables of those weeks should not be used.** The released OL31 files are from the GLM and later.
* **Sequencing depth was ignored** by the GLM of releases 1.0.2.0 to 1.0.3.0 (June to December 2022), which misses up to two thirds
  of the variants that the paired model finds. The released OL31 files, although from that time, were made with the paired design and
  are not affected.
* **`correction` had no effect** on the GLM, and its Bonferroni factor counted unpaired oligos as well: 27,340 instead of 26,786 tests in OL26.
* **Alleles that disagree** on position or sequence were dropped from the GLM without a message, and so were alleles spelled `Ref` or
  `R`. Version 2 names them.
* **Tiny p-values** were shown as `Inf`, or replaced by the largest finite value of the column. Version 2 computes them on the log
  scale.

### Crashes

* A single variant, or no variant with counts for both alleles, stopped the whole run after the first cell type. So did a variant
  whose alleles have the same RNA counts in every replicate, which is common with two replicates.
* Few oligos: DESeq2 cannot draw a trend of the dispersion through them. Version 2 uses their average instead, and says so.

### What `v2` keeps

* **The t-test** compares replicates of the RNA with the average of the plasmid. It sees neither the noise of the plasmid nor that of
  the barcodes. It is there for comparison with earlier results; use the GLM table.
* **No minimum plasmid count.** Alleles with few plasmid reads can still have large skews, with large errors.

## Running it: workflow, launchers, container

* **Nothing checked whether the reads belong to the dictionary.** Counts from the 1% of the reads that match by chance look like any
  other table. This happened twice with one of the lab's libraries. Version 2 stops if practically no read is in the dictionary,
  and warns below half.
* **Most count runs did not finish.** Of 24 launches in the lab's folders, 4 finished. 12 failed after the count table had been
  written, in a plot or a summary, 6 never ran a task, and 2 stopped without a failed task. Version 2 delivers each result as soon as
  it exists.
* **Failed runs looked successful.** The launchers printed where the results are, and ended with exit code 0.
* **Seven settings of a custom JSON file** were overwritten by the count launcher, and unknown settings were ignored everywhere.
  Version 2 refuses parameters it does not know.
* **The launchers moved or compressed the user's reference file.**
* **A run did not record what it was made with**: neither the version of the scripts, which were read from a shared folder that
  could change during the run, nor the container. Version 2 writes versions, parameters and inputs next to the results.
* **The container** was named by a moving label (`latest`), its recipe was not in the repository, and most of its R packages were
  not pinned.
* **Documentation.** Several columns were described wrongly. In particular, the column `Start:Stop` holds start and *length*.

### Speed and space

* One job held 60 to 70 CPUs for the whole run, while most of the time one was busy: real runs used 5 to 11% of the CPU time they
  had reserved. With Nextflow, every step asks for what it needs.
* Nothing could be resumed. After a failure in the last plot, or to add a replicate, everything was computed again.
* Nothing was cleaned up. Seven run folders of the lab hold 6.9 TB, of which 98 GB are dictionaries and count tables.
