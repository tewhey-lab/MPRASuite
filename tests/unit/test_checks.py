"""The five checks of the report: which numbers they show, and when they say "look at this"."""

import pytest

from mprasuite.checks import Check, five_checks, odd_oligos

AGREEMENT = {"barcodes": 200, "agreeing_barcodes": 150, "any_two_reads": 0.88, "any_two_clear_reads": 0.95}
MATCH = {"reads": {"pairs": 1000}, "dictionary": {"reads_assigned": 850, "agreement": AGREEMENT}}
UNEVEN = {"variants": 450, "judged": 400, "uneven": 10}
ODD = {"judged": 1000, "too_few_barcodes": 500, "without_barcode": 30, "inexact": 20, "one_other_sequence": 5, "uneven": UNEVEN, "alleles_not_compared": None}


def sample(name, counted, missing):
    return {"replicate": name, "flags": {"0": {"reads": counted}, "-": {"reads": missing}}, "counted": {"reads": counted}}


def cell(low, random=0.5, oligos=10, barcodes=1000):
    return {"very_active_oligos": oligos, "barcodes": barcodes, "with_little_rna": low, "random_with_little_rna": random}


COUNT = {"samples": [sample("p1", 85, 15), sample("k1", 90, 10)], "contradicted": {"GM12878": cell(100), "K562": cell(50)}}


def checks(match=MATCH, odd=ODD, count=COUNT) -> list[Check]:
    return five_checks(match, {"id": "LIB", "odd_oligos": odd}, count)


def agreement(**changed) -> Check:
    return checks(match=MATCH | {"dictionary": MATCH["dictionary"] | {"agreement": AGREEMENT | changed}})[1]


def lines(check: Check) -> list[tuple]:
    return [(n.value, n.what, n.normal, n.fine) for n in check.numbers]


def test_a_run_at_the_limits_is_fine():
    found = checks()
    assert [c.fine for c in found] == [True] * 5
    assert [lines(c) for c in found] == [
        [("85.0%", "of the read pairs are in a barcode with an oligo", "at least 85%", True)],
        [("88.0%", "of the time, two reads of a barcode both name its main oligo", "", None),
         ("95.0%", "the same without unclear reads, which have too many errors or fit several oligos", "at least 95%", True),
         ("75.0%", "of the barcodes with two reads or more: all reads name the main oligo", "", None)],
        [("2.0%", "of the oligos have no barcode (30 of 1,500)", "at most 2%", True),
         ("2.0%", "of the oligos show their exact sequence in fewer than 20% of their barcodes (20 of 1,000; 500 others have too few barcodes)", "at most 2%", True),
         ("25%", "of these (5) show one and the same other sequence in over half of their barcodes: the oligo file may be wrong there", "", None),
         ("2.5%", "of the variants are uneven: one allele has more than twice as many barcodes as the other (10 of 400; 50 others have too few barcodes)",
          "at most 2.5%", True),
         ("", "LIB.odd_oligos.tsv lists them", "", None)],
        [("85.0%", "of the reads have a barcode with an oligo in p1, the lowest of 2 samples", "at least 85%", True), ("90.0%", "in k1, the highest", "", None)],
        [("10.0%", "of the barcodes at most are on a wrong oligo, by the RNA of very active oligos (K562, the lowest cell type)", "at most 10% in one of the cell types", True),
         ("20.0%", "in GM12878", "", None)],
    ]  # fmt: skip


@pytest.mark.parametrize("number,line,changed", [
    (0, 0, {"match": MATCH | {"dictionary": MATCH["dictionary"] | {"reads_assigned": 849}}}),
    (1, 1, {"match": MATCH | {"dictionary": MATCH["dictionary"] | {"agreement": AGREEMENT | {"any_two_clear_reads": 0.949}}}}),
    (2, 0, {"odd": ODD | {"without_barcode": 41}}),
    (2, 1, {"odd": ODD | {"inexact": 29}}),
    (2, 3, {"odd": ODD | {"uneven": UNEVEN | {"uneven": 17}}}),
    (3, 0, {"count": COUNT | {"samples": [sample("p1", 84, 16), sample("k1", 90, 10)]}}),
    (3, 2, {"count": COUNT | {"samples": [sample("p1", 90, 10), sample("k1", 95, 5), sample("k2", 0, 0)]}}),
    (3, 0, {"count": COUNT | {"samples": [sample("p1", 0, 0)]}}),
    (4, 0, {"count": COUNT | {"contradicted": {"K562": cell(51), "GM12878": cell(100)}}}),
])  # fmt: skip
def test_what_is_out_of_range_is_pointed_out(number, line, changed):
    found = checks(**changed)
    assert [c.fine for c in found] == [i != number for i in range(5)] and found[number].advice
    assert [i for i, n in enumerate(found[number].numbers) if n.fine is False] == [line]


def test_reads_that_cannot_be_judged():
    old = agreement(any_two_clear_reads=None)
    assert old.fine is None and [n.value for n in old.numbers] == ["88.0%", "", "75.0%"] and "earlier releases" in old.numbers[1].what
    single = agreement(barcodes=0, agreeing_barcodes=0, any_two_reads=None, any_two_clear_reads=None)
    assert single.fine is None and lines(single) == [("", "No barcode with an oligo has two reads", "", None)]


def test_chance_in_a_small_library_is_not_called_a_problem():
    """Up to two standard deviations above the limit are not judged. In a large library this makes no difference."""
    for changed, line in (({"without_barcode": 40}, 0), ({"inexact": 28}, 1), ({"uneven": UNEVEN | {"uneven": 16}}, 3)):
        found = odd_oligos(ODD | changed, "LIB")
        assert found.fine is True and found.numbers[line].fine is None and "can be chance" in found.numbers[line].what and found.numbers[line].normal
    large = ODD | {"judged": 1_000_000, "uneven": {"variants": 400_000, "judged": 400_000, "uneven": 10_201}}
    assert odd_oligos(large, "LIB").numbers[3].fine is False


def test_enough_digits_to_see_the_side_of_the_limit():
    used = lambda reads: checks(match=MATCH | {"reads": {"pairs": 100_000}, "dictionary": MATCH["dictionary"] | {"reads_assigned": reads}})[0].numbers[0]
    assert [(used(n).value, used(n).fine) for n in (84_996, 85_000, 85_004, 84_900, 100_400)] == [
        ("84.996%", False), ("85.0%", True), ("85.0%", True), ("84.9%", False), ("100.0%", True)]  # fmt: skip
    odd = odd_oligos(ODD | {"judged": 1_000_000, "inexact": 20_400}, "LIB").numbers[1]
    assert (odd.value, odd.fine) == ("2.04%", False)


def test_too_few_oligos_or_variants_say_nothing_about_the_library():
    """Their numbers are shown, but only the oligos without a barcode can be judged."""
    selection = ODD | {"judged": 700, "too_few_barcodes": 800, "inexact": 700, "uneven": {"variants": 81, "judged": 40, "uneven": 40}}
    few = odd_oligos(selection, "LIB")
    assert [(n.value, n.fine) for n in few.numbers] == [("2.0%", True), ("100.0%", None), ("1%", None), ("100.0%", None), ("", None)]
    assert "(700 of 700; 800 others" in few.numbers[1].what and "too few to say" in few.numbers[1].what and "too few to say" in few.numbers[3].what
    # a twentieth as many variants as oligos is enough, if at least half of the variants can be judged
    for variants, judged, fine in ((75, 75, False), (74, 74, None), (150, 75, False), (152, 75, None)):
        assert odd_oligos(ODD | {"uneven": {"variants": variants, "judged": judged, "uneven": 30}}, "LIB").numbers[3].fine is fine, (variants, judged)
    nothing = odd_oligos(ODD | {"judged": 0, "too_few_barcodes": 1500, "inexact": 0, "one_other_sequence": 0, "uneven": UNEVEN | {"judged": 0, "uneven": 0}}, "LIB")
    assert nothing.fine is True and [n.what for n in nothing.numbers[1:]] == [
        "No oligo has 10 barcodes with five reads or more, so that the sequences cannot be judged",
        "No variant has 80 barcodes with two reads or more, so that its alleles cannot be compared", "LIB.odd_oligos.tsv lists them"]  # fmt: skip


def test_what_is_not_known_about_the_oligos_is_left_out():
    alone = odd_oligos(ODD | {"uneven": None, "one_other_sequence": None, "alleles_not_compared": "attributes.tsv: no column SNP"}, "LIB")
    assert alone.fine is True and [n.what for n in alone.numbers[2:]] == ["The alleles were not compared: attributes.tsv: no column SNP", "LIB.odd_oligos.tsv lists them"]
    clean = odd_oligos(ODD | {"without_barcode": 0, "too_few_barcodes": 1, "inexact": 0, "one_other_sequence": 0, "uneven": UNEVEN | {"judged": 450, "uneven": 0}}, "LIB")
    assert [n.value for n in clean.numbers] == ["0.0%", "0.0%", "0.0%"]
    assert clean.numbers[1].what.endswith("(0 of 1,000; 1 other has too few barcodes)") and clean.numbers[2].what.endswith("(0 of 450)")


@pytest.mark.parametrize("cells,values,fine,unknown", [
    ({"A": cell(900), "B": cell(10)}, ["2.0%", "180.0%"], True, ""),
    ({"A": cell(900), "B": cell(10, oligos=9)}, ["180.0%"], False, "B"),
    ({"A": cell(900, oligos=9), "B": cell(0, random=0.049)}, [], None, "A, B"),
    ({"A": cell(0, barcodes=99)}, [], None, "A"),
    ({"A": cell(0, barcodes=100)}, ["0.0%"], True, ""),
])  # fmt: skip
def test_one_cell_type_is_enough_to_clear_the_dictionary(cells, values, fine, unknown):
    """But it needs very active oligos, and so much RNA that at least 50 random barcodes in their place would show hardly any."""
    found = checks(count=COUNT | {"contradicted": cells})[4]
    assert found.fine is fine and [n.value for n in found.numbers if n.value] == values
    remarks = [n.what for n in found.numbers if not n.value]
    assert len(remarks) == bool(unknown) and all(r.startswith(f"Cannot be judged in {unknown}: too few very active oligos") for r in remarks)
    several = len(values) > 1
    assert [n.normal for n in found.numbers if n.value] == (["at most 10%" + " in one of the cell types" * several] + [""] * several)[:len(values)]


def test_no_rna_to_judge():
    found = checks(count=COUNT | {"contradicted": {}})[4]
    assert found.fine is None and lines(found) == [("", "Cannot be judged: there is no RNA, or no plasmid", "", None)]


def test_only_the_steps_that_ran_are_checked():
    questions = [c.question for c in checks()]
    assert [c.question for c in five_checks(MATCH, None, None)] == questions[:2]
    assert [c.question for c in five_checks(None, None, COUNT)] == questions[3:]
    # summaries of older versions lack these numbers
    old = {"reads": {"pairs": 5}, "dictionary": {"reads_assigned": 4}}
    assert five_checks(old, {"id": "LIB"}, {"samples": COUNT["samples"]}) == checks()[3:4]
    assert five_checks(None, None, None) == []
