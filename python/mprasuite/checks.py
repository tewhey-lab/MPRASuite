"""Five checks that a run can make by itself: is the dictionary sound, and do the counts belong to it?

Each has one or more numbers with a normal range. The ranges come from OL26, OL31 and OL50, and from failures that were planted into OL26, see
docs/USAGE.md.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import sqrt

# Oligos and variants are judged with this many barcodes or more
WELL_READ_BARCODES = 10  # each with five reads or more
FEW_EXACT = 0.2  # of them; as in rust/mpra-core/src/dictionary.rs, which looks for the commonest other sequence then
BARCODES_OF_BOTH_ALLELES = 80  # together, each with two reads or more
VERY_ACTIVE_OLIGOS = 10
RANDOM_BARCODES = 50  # with hardly any RNA that chance would put into them, or their share is too uncertain

LEAST_PAIRS_USED = 0.85
LEAST_AGREEMENT = 0.95
MOST_WITHOUT_BARCODE = 0.02
MOST_INEXACT = 0.02
MOST_UNEVEN = 0.025
LEAST_TAGS_COUNTED = 0.85
MOST_CONTRADICTED = 0.1


@dataclass
class Number:
    """One line of a check. Without a value, it is a remark."""

    value: str
    what: str
    normal: str = ""  # no range: for information only
    fine: bool | None = None  # None: not judged


@dataclass
class Check:
    question: str
    numbers: list[Number]
    advice: str = ""  # where to look if it is not fine

    @property
    def fine(self) -> bool | None:
        judged = [number.fine for number in self.numbers if number.fine is not None]
        return all(judged) if judged else None


def five_checks(match: dict | None, match_qc: dict | None, count: dict | None) -> list[Check]:
    """From the summaries of the steps that ran."""
    checks = []
    if match and "agreement" in match["dictionary"]:
        checks += [read_pairs(match), agreement(match["dictionary"]["agreement"])]
    if match_qc and "odd_oligos" in match_qc:
        checks.append(odd_oligos(match_qc["odd_oligos"], match_qc["id"]))
    if count:
        checks.append(tag_reads(count["samples"]))
        if "contradicted" in count:
            checks.append(contradicted(count["contradicted"]))
    return checks


def percent(value: float, digits: int = 1) -> str:
    return f"{value:.{digits}%}"


def at_least(limit: float, value: float, what: str) -> Number:
    return _judged(value, what, f"at least {100 * limit:g}%", lambda shown: shown >= limit)


def at_most(limit: float, value: float, what: str) -> Number:
    return _judged(value, what, f"at most {100 * limit:g}%", lambda shown: shown <= limit)


def _judged(value: float, what: str, normal: str, is_fine) -> Number:
    """The value has enough digits to see on which side of the limit it is."""
    fine = is_fine(value)
    digits = next((n for n in range(1, 8) if is_fine(round(value, n + 2)) == fine), 8)
    return Number(percent(value, digits), what, normal, fine)


def read_pairs(match: dict) -> Check:
    used, pairs = match["dictionary"]["reads_assigned"], match["reads"]["pairs"]
    # the errors of the old programs count some reads several times
    share = min(used / pairs, 1) if pairs else 0
    return Check(
        "Are the read pairs of the dictionary used?",
        [at_least(LEAST_PAIRS_USED, share, "of the read pairs are in a barcode with an oligo")],
        "The table of read pairs below says where they are lost. Do the linkers, the barcode length and the oligo file belong to this library?",
    )


def agreement(found: dict) -> Check:
    """In saturation mutagenesis, many reads with an error are as close to one mutant as to another. So only clear reads can be judged in
    all libraries. The old aligner does not say which reads are unclear."""
    question = "Do the reads of a barcode name the same oligo?"
    both, clear = found["any_two_reads"], found["any_two_clear_reads"]
    if both is None:
        return Check(question, [Number("", "No barcode with an oligo has two reads")])
    numbers = [Number(percent(both), "of the time, two reads of a barcode both name its main oligo")]
    if clear is None:
        numbers.append(Number("", "The aligner of earlier releases also gives unclear reads an oligo, so that this cannot be judged"))
    else:
        numbers.append(at_least(LEAST_AGREEMENT, clear, "the same without unclear reads, which have too many errors or fit several oligos"))
    numbers.append(Number(percent(found["agreeing_barcodes"] / found["barcodes"]), "of the barcodes with two reads or more: all reads name the main oligo"))
    return Check(question, numbers, "PCR may have joined pieces of different molecules, or the barcodes are shorter than barcode_length says.")


def odd_oligos(found: dict, library: str) -> Check:
    judged, too_few, without = found["judged"], found["too_few_barcodes"], found["without_barcode"]
    inexact, one_other, uneven = found["inexact"], found["one_other_sequence"], found["uneven"]
    oligos = judged + too_few
    numbers = [_share(MOST_WITHOUT_BARCODE, without, oligos, "of the oligos have no barcode")]
    if judged:
        what = f"of the oligos show their exact sequence in fewer than {percent(FEW_EXACT, 0)} of their barcodes"
        numbers.append(_share(MOST_INEXACT, inexact, judged, what, too_few, enough=judged >= too_few))
    else:
        numbers.append(Number("", f"No oligo has {WELL_READ_BARCODES} barcodes with five reads or more, so that the sequences cannot be judged"))
    if inexact and one_other is not None:
        numbers.append(Number(percent(one_other / inexact, 0), f"of these ({one_other:,}) show one and the same other sequence in over half of their barcodes"
                              + (": the oligo file may be wrong there" if one_other else "")))  # fmt: skip
    if uneven and uneven["judged"]:
        what = "of the variants are uneven: one allele has more than twice as many barcodes as the other"
        # a few control variants in a library of something else say little about it
        enough = uneven["judged"] >= max(uneven["variants"] / 2, oligos / 20)
        numbers.append(_share(MOST_UNEVEN, uneven["uneven"], uneven["judged"], what, uneven["variants"] - uneven["judged"], enough))
    elif uneven:
        numbers.append(Number("", f"No variant has {BARCODES_OF_BOTH_ALLELES} barcodes with two reads or more, so that its alleles cannot be compared"))
    if found["alleles_not_compared"]:
        numbers.append(Number("", f"The alleles were not compared: {found['alleles_not_compared']}"))
    if without or inexact or (uneven and uneven["uneven"]):
        numbers.append(Number("", f"{library}.odd_oligos.tsv lists them"))
    return Check("Are there odd oligos?", numbers,
                 "Is it the oligo file of this library, and are the alleles in the attributes the right ones? The list shows which oligos to look at.")  # fmt: skip


def _share(limit: float, part: int, whole: int, what: str, others: int = 0, enough: bool = True) -> Number:
    """A share that should be at most `limit`. `enough`: if fewer than half of the oligos or variants have enough barcodes, these are a selection
    and say little about the library. In small libraries a few more than allowed can be chance: up to two standard deviations are not judged."""
    text = f"{what} ({part:,} of {whole:,}" + (f"; {others:,} other{'s have' if others > 1 else ' has'} too few barcodes" if others else "") + ")"
    if not enough:
        return Number(percent(part / whole), f"{text}. These are too few to say something about the library")
    number = at_most(limit, part / whole, text)
    if not number.fine and part <= limit * whole + 2 * sqrt(limit * whole):
        return Number(number.value, f"{text}. In so few, this can be chance", number.normal)
    return number


def tag_reads(samples: list[dict]) -> Check:
    shares = {s["replicate"]: s["counted"]["reads"] / total for s in samples if (total := sum(f["reads"] for f in s["flags"].values()))}
    numbers = []
    if shares:
        low, high = min(shares, key=shares.get), max(shares, key=shares.get)
        several = f", the lowest of {len(shares)} samples" if len(shares) > 1 else ""
        numbers.append(at_least(LEAST_TAGS_COUNTED, shares[low], f"of the reads have a barcode with an oligo in {low}{several}"))
    if len(shares) > 1:
        numbers.append(Number(percent(shares[high]), f"in {high}, the highest"))
    if empty := [s["replicate"] for s in samples if s["replicate"] not in shares]:
        numbers.append(Number("", f"No reads: {', '.join(empty)}", fine=False))
    return Check(
        "Do the tag reads belong to the dictionary?", numbers,
        "If one sample is much lower than the others, it may be from another library. If all are low, the dictionary needs more reads, or the barcode is "
        "not where barcode_offset and barcode_orientation say.",
    )  # fmt: skip


def contradiction(found: dict) -> float | None:
    """Barcodes with hardly any RNA in very active oligos, relative to random barcodes in their place. That is the largest share of barcodes that
    can be on random oligos; it is smaller if some have a reporter that does not work. None if chance alone could not show it."""
    random = found["barcodes"] * found["random_with_little_rna"]
    if found["very_active_oligos"] < VERY_ACTIVE_OLIGOS or random < RANDOM_BARCODES:
        return None
    return found["with_little_rna"] / random


def contradicted(cells: dict[str, dict]) -> Check:
    """All cell types have the same barcodes, so that the lowest limit counts. It is higher where there are few RNA molecules."""
    question = "Does the RNA fit the oligos?"
    if not cells:
        return Check(question, [Number("", "Cannot be judged: there is no RNA, or no plasmid")])
    shares = {cell: share for cell, found in cells.items() if (share := contradiction(found)) is not None}
    lowest, *others = sorted(shares, key=shares.get) or [None]
    numbers = []
    if lowest is not None:
        place = f"{lowest}, the lowest cell type" if others else lowest
        numbers.append(at_most(MOST_CONTRADICTED, shares[lowest], f"of the barcodes at most are on a wrong oligo, by the RNA of very active oligos ({place})"))
        numbers += [Number(percent(shares[cell]), f"in {cell}") for cell in others]
    if others:
        numbers[0].normal += " in one of the cell types"
    if unknown := [cell for cell in cells if cell not in shares]:
        # with most barcodes on wrong oligos, no oligo looks active
        numbers.append(Number("", f"Cannot be judged in {', '.join(unknown)}: too few very active oligos, or too little RNA. If this library should have very active oligos, "
                              "its barcodes may be on wrong ones"))  # fmt: skip
    return Check(question, numbers,
                 "Barcodes may be on wrong oligos, which the reads of the dictionary cannot show. It can also be a cell type with few RNA molecules: OL26 has 12% in GM12878, "
                 "although its dictionary is sound.")  # fmt: skip
