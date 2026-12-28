# ENCODE reproduction

mprasuite 2.0.0.dev0, commit 6787048-dirty, 2026-12-24, Intel(R) Xeon(R) Gold 6150 CPU @ 2.70GHz

The dictionaries of OL26 and OL31 are compared completely, that of OL50 for the barcodes that start with ACGT. For OL41 and OL42 only the model step is checked, OL41 with
a tolerance that `run_encode.py` explains. Accepted differences
are at barcodes that depend on the order of the reads, which the original run did not fix. These commands repeat it:

    scripts/test.sh encode-full --slurm --steps model,counts
    scripts/test.sh encode-full --slurm --steps dictionary --experiments ENCSR274WZF,ENCSR811QES,ENCSR753ZRI
    scripts/test.sh encode-full --slurm --steps dictionary --experiments ENCSR909JVP --barcode-prefix ACGT

| experiment | library | file | accession | verdict | rows | differences | accepted | largest relative difference | minutes | note |
| --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| ENCSR274WZF ENCSR811QES | OL26 | dictionary | ENCFF322QMI | like a rerun | 22671738 | 0 | 9319 |  | 16.9 | 9319 differences were accepted because the barcode is among the 5744585 that depend on the order of the reads: AAAAAAAAATAGGTATCAGC, AAAAAAAATAGGTATCAGCT, AAAAAAATTAATATACTGTT, ... |
| ENCSR753ZRI | OL31 | dictionary | ENCFF145MGE | like a rerun | 17366792 | 0 | 713 |  | 18.1 | 713 differences were accepted because the barcode is among the 1380845 that depend on the order of the reads: AAAATTTTCTCTTTGAGAAT, AAACAAGGGAACTGTGTGTA, AAACCAGCTAGTGAATGACA, ... |
| ENCSR909JVP | OL50 | dictionary | ENCFF658STL | reproduces | 415344 | 0 | 0 |  | 90.3 |  |
| ENCSR811QES | OL26 | HepG2 counts | ENCFF933XSH | reproduces | 14789135 | 0 | 0 |  | 5.5 | 1287195 rows without any count were ignored in expected |
| ENCSR274WZF | OL26 | K562 counts | ENCFF118YOD | reproduces | 15275458 | 0 | 0 |  | 5.5 | 800872 rows without any count were ignored in expected |
| ENCSR753ZRI | OL31 | K562 counts | ENCFF759PPO | reproduces | 11727785 | 0 | 0 |  | 2.3 | 405480 rows without any count were ignored in expected |
| ENCSR909JVP | OL50 | K562 counts | ENCFF769XOF | reproduces | 51696091 | 0 | 0 |  | 19.0 | 1821215 rows without any count were ignored in expected |
| ENCSR888DPV | OL26 | A549 activity | ENCFF275URF | reproduces | 54680 | 0 |  | 0 | 1.8 |  |
| ENCSR811QES | OL26 | HepG2 activity | ENCFF014OSB | reproduces | 54680 | 0 |  | 0 | 1.8 |  |
| ENCSR274WZF | OL26 | K562 activity | ENCFF106TMP | reproduces | 54680 | 0 |  | 0 | 1.8 |  |
| ENCSR856SQG | OL26 | SKNSH activity | ENCFF902ZCC | reproduces | 54680 | 0 |  | 0 | 1.8 |  |
| ENCSR888DPV | OL26 | A549 variant | ENCFF023ITH | reproduces | 26500 | 0 |  | 0 | 1.8 |  |
| ENCSR811QES | OL26 | HepG2 variant | ENCFF797YQL | reproduces | 26500 | 0 |  | 0 | 1.8 |  |
| ENCSR274WZF | OL26 | K562 variant | ENCFF262PXE | reproduces | 26500 | 0 |  | 0 | 1.8 |  |
| ENCSR856SQG | OL26 | SKNSH variant | ENCFF465ICY | reproduces | 26500 | 0 |  | 0 | 1.8 |  |
| ENCSR645XWQ | OL31 | A549 activity | ENCFF772GNQ | reproduces | 59567 | 0 |  | 0 | 3.2 |  |
| ENCSR410EJE | OL31 | GM12878 activity | ENCFF178TFM | reproduces | 59567 | 0 |  | 0 | 3.2 |  |
| ENCSR222QJT | OL31 | HepG2 activity | ENCFF909YEL | reproduces | 59567 | 0 |  | 0 | 3.2 |  |
| ENCSR753ZRI | OL31 | K562 activity | ENCFF842RUM | reproduces | 59567 | 0 |  | 0 | 3.2 |  |
| ENCSR505LQA | OL31 | SKNSH activity | ENCFF329RAT | reproduces | 59567 | 0 |  | 0 | 3.2 |  |
| ENCSR645XWQ | OL31 | A549 variant | ENCFF514YKU | reproduces | 26030 | 0 |  | 0 | 3.2 |  |
| ENCSR410EJE | OL31 | GM12878 variant | ENCFF133LIK | reproduces | 26030 | 0 |  | 0 | 3.2 |  |
| ENCSR222QJT | OL31 | HepG2 variant | ENCFF629BDS | reproduces | 26030 | 0 |  | 0 | 3.2 |  |
| ENCSR753ZRI | OL31 | K562 variant | ENCFF793IQS | reproduces | 26030 | 0 |  | 0 | 3.2 |  |
| ENCSR505LQA | OL31 | SKNSH variant | ENCFF153VGD | reproduces | 26030 | 0 |  | 0 | 3.2 |  |
| ENCSR694VUM | OL50 | HepG2 activity | ENCFF876WFL | reproduces | 311530 | 0 |  | 0 | 2.9 |  |
| ENCSR909JVP | OL50 | K562 activity | ENCFF731PHB | reproduces | 311530 | 0 |  | 0 | 2.9 |  |
| ENCSR386XIB | OL41 | SKNSH activity | ENCFF094EUR | reproduces | 242774 | 0 |  | 0 | 1.9 |  |
| ENCSR386XIB | OL41 | SKNSH variant | ENCFF471LFG | reproduces | 118628 | 0 |  | 0.0004 | 1.9 |  |
| ENCSR443ZPY | OL41B | HCT116 activity | ENCFF945UBA | reproduces | 242774 | 0 |  | 0 | 2.3 |  |
| ENCSR554UKK | OL41B | HepG2 activity | ENCFF734CRQ | reproduces | 242774 | 0 |  | 0 | 2.3 |  |
| ENCSR443ZPY | OL41B | HCT116 variant | ENCFF320QAF | reproduces | 118806 | 0 |  | 0 | 2.3 |  |
| ENCSR554UKK | OL41B | HepG2 variant | ENCFF810EGX | reproduces | 118806 | 0 |  | 0 | 2.3 |  |
| ENCSR873QHK | OL42 | HCT116 activity | ENCFF966ZKK | reproduces | 251818 | 0 |  | 0 | 4.0 |  |
| ENCSR833BYO | OL42 | HepG2 activity | ENCFF539GVZ | reproduces | 251818 | 0 |  | 0 | 4.0 |  |
| ENCSR579QGV | OL42 | SKNSH activity | ENCFF521IVN | reproduces | 251818 | 0 |  | 0 | 4.0 |  |
| ENCSR873QHK | OL42 | HCT116 variant | ENCFF142YIU | reproduces | 95462 | 0 |  | 0 | 4.0 |  |
| ENCSR833BYO | OL42 | HepG2 variant | ENCFF592VHT | reproduces | 95462 | 0 |  | 0 | 4.0 |  |
| ENCSR579QGV | OL42 | SKNSH variant | ENCFF796IFY | reproduces | 95462 | 0 |  | 0 | 4.0 |  |
