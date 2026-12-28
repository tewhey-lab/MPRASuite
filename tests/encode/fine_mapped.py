#!/usr/bin/env python3
"""What is known about the variants of OL41 and OL42, as a table for `tests/comparison/run_methods.py --pip`.

    python tests/encode/fine_mapped.py --truth DIR        writes DIR/fine_mapped.tsv.gz

The two libraries hold variants that were fine-mapped as causes of differences in gene expression (GTEx). The table has for each variant SNP, as in the attributes;
PIP, the probability that it is the cause, the highest of all tissues and genes; and effect, the effect of the alternative allele on the expression of the gene in the
tissue where the association is strongest. It is made from the data that Siraj et al. deposited (https://doi.org/10.5281/zenodo.15297965, CC BY-NC 4.0): 1 GB to download.
"""

import argparse
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from fetch import download

SOURCE = {"url": "https://zenodo.org/api/records/15297965/files/data_preprocess.zip/content", "size": 970231136, "md5": "79a2784d13a2745b8bc1baaccd370fb1"}
MEMBER = "core_mpra.txt.gz"  # one row for each variant, cell type, and association


def fine_mapped(rows: pd.DataFrame) -> pd.DataFrame:
    rows = rows[(rows["cohort"] == "GTEx") & rows["pip"].notna()].drop_duplicates()
    rows = rows.assign(effect=rows["beta_marginal"] * orientation(rows["variant"], rows["variant_hg38"]))
    strength = rows["z"].abs()
    strongest = rows[strength == strength.groupby(rows["variant"]).transform("max")]
    table = pd.DataFrame({"PIP": rows.groupby("variant")["pip"].max(), "effect": strongest.groupby("variant")["effect"].mean()})
    table.index = table.index.str.removeprefix("chr").rename("SNP")
    return table


def orientation(variant: pd.Series, in_hg38: pd.Series) -> np.ndarray:
    """1 if the alternative allele of the library, which has the alleles of hg19, is also that of hg38, on which GTEx reports the effects; -1 if it is the reference
    allele there, as for 1% of the variants. NaN if nobody can tell: the alleles are others, or look the same on both strands."""
    (ref, alt), (ref38, alt38) = ((names.str.split("[:_]").str[2], names.str.split("[:_]").str[3]) for names in (variant, in_hg38))
    other_ref, other_alt = (allele.str.translate(str.maketrans("ACGT", "TGCA")).str[::-1] for allele in (ref38, alt38))
    exchanged = (ref == alt38) & (alt == ref38)
    cases = [((ref == ref38) & (alt == alt38), 1), (exchanged & (ref == other_ref), np.nan), (exchanged, -1),
             ((ref == other_ref) & (alt == other_alt), 1), ((ref == other_alt) & (alt == other_ref), -1)]  # fmt: skip
    return np.select([case for case, _ in cases], [sign for _, sign in cases], np.nan)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--truth", required=True, type=Path, help="directory filled by fetch.py")
    a = parser.parse_args()
    archive = a.truth / "siraj" / "data_preprocess.zip"
    print(archive, download(SOURCE["url"], archive, SOURCE["size"], SOURCE["md5"]))
    with zipfile.ZipFile(archive) as files:
        name = next(name for name in files.namelist() if Path(name).name == MEMBER)
        with files.open(name) as file:
            rows = pd.read_csv(file, sep="\t", compression="gzip", usecols=["variant", "variant_hg38", "cohort", "pip", "z", "beta_marginal"], low_memory=False)
    table = fine_mapped(rows)
    table.to_csv(a.truth / "fine_mapped.tsv.gz", sep="\t")
    print(f"{len(table)} variants, {(table['PIP'] >= 0.9).sum()} with a PIP of 0.9 or more, {table['effect'].isna().sum()} without a known direction")


if __name__ == "__main__":
    main()
