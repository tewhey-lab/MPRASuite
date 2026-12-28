#!/usr/bin/env python3
"""Write the inputs of the R compatibility tests: doubles.txt, ids.txt and columns.tsv.

expected/ is what R makes of them:  Rscript oracle.R   (in the legacy container; see ../run_legacy.sh)
"""

import random
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
rng = np.random.default_rng(20261223)
random.seed(20261223)

n = 160
integers = rng.integers(10**14, 10**15, n)
doubles = np.concatenate([
    rng.normal(0, 3, n),                                                        # log fold changes
    rng.lognormal(5, 2, n),                                                     # normalised counts
    10.0 ** rng.uniform(-320, 0, n),                                            # p-values
    rng.integers(0, 2_000_000, n) / 5,                                          # means of five counts
    rng.integers(0, 2_000_000, n) / 3,
    np.round(rng.uniform(-1000, 1000, n), 3),                                   # short decimals
    rng.integers(1, 10**6, n) * 10.0 ** rng.integers(-12, 16, n),               # fixed or scientific?
    rng.integers(-(10**17), 10**17, n).astype(float),                           # around the 15th digit
    10.0 ** rng.integers(-30, 31, n) * (1 + rng.integers(-40, 41, n) * 2.0**-52),  # next to powers of ten
    (integers + 0.5) * 10.0 ** rng.integers(-40, 20, n),                        # next to rounding boundaries
    (integers // 10 * 10 + 5) * 10.0 ** rng.integers(-27, -22, n),              # scaled by inexact powers of ten
    [0.0, -0.0, 1e5, 1e-5, 1e-4, 123456.0, 1e15, 1e16, 5e-324, 1.7976931348623157e308, 999999999999999.9,
     99999.99999999999, 0.00012345, 0.000012345, float("inf"), float("-inf"), float("nan")],
])  # fmt: skip
(HERE / "doubles.txt").write_text("".join(f"{float(x).hex()}\n" for x in doubles))

ids = {"".join(chr(random.randint(32, 126)) for _ in range(random.randint(1, 8))) for _ in range(500)}
ids |= {"".join(random.choice("aAbB1_:-(;). ") for _ in range(random.randint(1, 6))) for _ in range(500)}
for _ in range(120):
    snp = f"{random.choice([1, 2, 10, 'X'])}:{random.randint(1, 3000)}:{random.choice(['A', 'AG'])}:{random.choice('CT')}"
    ids |= {f"{snp}:R:wC", f"{snp}:A:wC", f"{snp}:A:wC:Alt_1", f"({snp}:R:wC;{snp}:R:wL)", snp.replace(":", "_")}
ids = sorted(i for i in ids if i.strip())
random.shuffle(ids)
(HERE / "ids.txt").write_text("".join(f"{i}\n" for i in ids))

columns = {
    "ID": ["a", "b", "c", "d", "e", "f"],
    "integer": ["1", "2", "007", "", "NA", "+5"],
    "md-tag": ["1", "2.50", "1e5", " 3 ", "NA", "-0"],
    "1kg": ["T", "F", "TRUE", "", "NA", "FALSE"],
    "only_T": ["T"] * 6,  # an allele column like this becomes TRUE
    "alleles": ["T", "A", "", "NA", "TRUE", "F"],
    "largest integer": ["2147483647", "1", "2", "3", "4", "5"],
    "too large": ["2147483648", "1", "2", "3", "4", "12345678901234567"],
    "missing": ["NA"] * 6,
    "blank": [""] * 6,
    "quoted": ['"x y"', '"a""b"', "c", "d", '"NA"', "f"],
    "spaces": [" lead", "trail ", "in side", "x", "y", "z"],
    "dup": ["1", "2", "3", "4", "5", "6"],
    "dup ": ["1", "2", "3", "4", "5", "6"],
    "dup.1": ["1", "2", "3", "4", "5", "6"],
    "if": ["Inf", "-Inf", "NaN", "1.0", "2", "3"],
    "_u": ["1.", ".5", "5e-324", "1E3", "0.1", "100000"],
    ".5x": ["tRUE", "true", "false", "F", "T", "x"],
    ".ok": ["1", "X", "22", "01", "Y", "MT"],
    "": ["1:2", "3", "4", "5", "6", "7"],
}
rows = ["\t".join(row) for row in zip(*columns.values())]
rows[-1] = rows[-1].rsplit("\t", 3)[0]  # a short row
(HERE / "columns.tsv").write_text("\n".join(["\t".join(columns), *rows]) + "\n")
