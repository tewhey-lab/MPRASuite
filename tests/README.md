# Tests

[docs/TESTING.md](../docs/TESTING.md) explains how to run them, what a failure means, and how to add a case.

| directory | content |
| --- | --- |
| `unit/` | one file per module, with worked examples |
| `golden/test_pipeline.py` | the commands against `golden/pipeline/`: results of the original code, reviewed results of `v2`, simulated truth |
| `golden/test_robustness.py` | results do not depend on threads or lanes; damaged input is an error |
| `golden/pipeline/` | `match/`, `count/`, `model/`, `micro/`: input, and what each original version made of it (`provenance.json` says how); `v2/`: reviewed results of `v2`; `harness.py`: running and comparing |
| `golden/count/`, `golden/model/`, `golden/stats/` | more results of the original scripts, of MPRAmodel and of DESeq2 itself, for one component each |
| `nextflow/` | the workflow, with stand-ins for the commands |
| `comparison/` | the model with mpralm and MPRAnalyze: `run_methods.py`; data with a known answer from real barcodes (`datasets.py`), and scores (`score.py`). All steps with MPRAsnakeflow: `run_snakeflow.py`, its settings (`snakeflow.py`), and the statistics of IGVF (`bcalm.py`). Dictionary and barcode counts of any two pipelines, or of two versions of one: `measures.py` |
| `legacy/` | runs the original code in its containers. `frozen/` holds the scripts behind the released files, unchanged |
| `encode/` | fetches released ENCODE files and reproduces them; `RESULTS.md` is the last result. `barcode_evidence.py` shows on the same files what the p-values and the hold-out are worth, and `fine_mapped.py` gets what genetics says about the variants of OL41 and OL42 |
| `benchmark/` | time and memory against a baseline and the original code |
| `data/` | excerpts of released files for the unit tests |
