"""The numbers in the HTML report, which is what most users read first. All numbers here are different, so that none can be
mistaken for another."""

import re

from mprasuite.report import render

STEP = {"preset": "v2", "options": {"max_error": 0.05, "cutoff": 0.01}, "warnings": []}
SUMMARIES = {
    "match": STEP | {"reads": {"pairs": 1234567, "merged": 1200000}, "reference_oligos": 80, "warnings": ["a < b"],
                     "dictionary": {"barcodes": 30000, "barcodes_assigned": 23456, "oligos_covered": 76}},
    "match_qc": {"barcodes_per_oligo": {"median": 255.0, "mean": 270.4}},
    "count": STEP | {"counted_barcodes": 4567, "oligos": 78, "samples": [
        {"replicate": "p1", "celltype": "DNA", "counted": {"barcodes": 21, "reads": 1500},
         "flags": {"0": {"barcodes": 22, "reads": 1520}, "1": {"barcodes": 2, "reads": 80}, "2": {"barcodes": 3, "reads": 100},
                   "-": {"barcodes": 9, "reads": 800}}},
        {"replicate": "k1", "celltype": "K562", "counted": {"barcodes": 0, "reads": 0}, "flags": {}}]},
    "model": STEP | {
        "cell_types": {
            "K562": {"oligos_tested": 77, "oligos_active": 31,
                     "glm": {"variants": 38, "variants_with_active_allele": 17, "skewed_at_fdr": {"0.1": 7, "0.05": 5, "0.01": 3}},
                     "ttest": {"variants": 37, "variants_with_active_allele": 16, "skewed_at_fdr": {"0.1": 8, "0.05": 6, "0.01": 4}}},
            "HepG2": {"oligos_tested": 75, "oligos_active": 29}},
        "unstable_oligos": {"K562_activity": ["o1", "o2"], "K562_variants": ["o2", "o3"]}},
}  # fmt: skip


def rows(page):
    return [re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", row, re.DOTALL) for row in re.findall(r"<tr>(.*?)</tr>", page, re.DOTALL)]


def test_every_number_of_the_report():
    page = render("LIB", SUMMARIES, {})
    assert re.findall(r"<b>(.*?)</b><span class=\"muted\">(.*?)</span>", page) == [
        ("1,234,567", "read pairs"), ("23,456", "barcodes with one oligo"), ("95.0%", "of oligos have a barcode"),
        ("255", "barcodes per oligo (median)"), ("4,567", "barcodes counted"), ("78", "oligos"), ("2", "replicates")]  # fmt: skip
    for row in (
        ["p1", "DNA", "2,500", "60.0%", "3.2%", "4.8%", "32.0%", "21"],
        ["k1", "K562", "0", "–", "–", "–", "–", "0"],
        ["K562", "77", "31", "38", "17", "7", "5", "3"],
        ["HepG2", "75", "29", "–", "–", "–", "–", "–"],
        ["<code>max_error</code>", "<code>0.05</code>"],
    ):
        assert row in rows(page), row
    assert "did not converge for 3 oligos; their estimates are less reliable" in page
    assert "adjusted p-value of at most 0.01" in page
    assert "<li>match: a &lt; b</li>" in page


def test_checks_and_lost_read_pairs():
    reads = {"pairs": 1000, "merged": 960, "junk": 1, "not_merged": 39, "too_short": 2, "no_linker": 3, "short_barcode": 4, "barcode_with_n": 5, "oligo_length": 6,
             "outside_prefix": 0, "extracted": 940, "unmapped": 7, "above_error": 80, "ambiguous": 13, "within_error": 840}  # fmt: skip
    agreement = {"barcodes": 20, "agreeing_barcodes": 15, "any_two_reads": 0.8, "any_two_clear_reads": 0.9}
    match = STEP | {"reads": reads, "reference_oligos": 80, "dictionary": {"barcodes_assigned": 100, "oligos_covered": 76, "reads_assigned": 860, "agreement": agreement}}
    page = render("LIB", {"match": match}, {})
    assert "<h2>Two checks</h2>" in page and page.index("Two checks") < page.index("Which barcode belongs to which oligo")
    table = page[page.index('<table class="checks">'):page.index("Which barcode belongs to which oligo")]
    lines = [[re.sub("<.*?>", "", cell).strip() for cell in re.findall(r"<t[dh].*?</t[dh]>", row, re.DOTALL)] for row in table.split("<tr")[2:]]
    assert lines == [["Are the read pairs of the dictionary used?", "86.0%", "of the read pairs are in a barcode with an oligo", "at least 85%", "ok"],
                     ["Do the reads of a barcode name the same oligo?", "80.0%", "of the time, two reads of a barcode both name its main oligo", "", ""],
                     ["90.0%", "the same without unclear reads, which have too many errors or fit several oligos", "at least 95%", "look at this"],
                     ["75.0%", "of the barcodes with two reads or more: all reads name the main oligo", "", ""],
                     ["", "PCR may have joined pieces of different molecules, or the barcodes are shorter than barcode_length says."]]  # fmt: skip
    assert re.findall(r'rowspan="(\d+)"', table) == ["1", "4"]
    lost = [row for row in rows(page) if len(row) == 3]
    assert lost[1:] == [
        ["Read 1 and read 2 do not merge", "40", "4.00%"], ["No linker found", "3", "0.30%"],
        ["N in the barcode, or barcode or oligo of the wrong length", "17", "1.70%"], ["No alignment to any oligo", "7", "0.70%"],
        ["Too many errors, more than 5% of the oligo", "80", "8.00%"], ["Fits several oligos equally well", "13", "1.30%"], ["Matches one oligo", "840", "84.00%"]]  # fmt: skip
    assert "In the end 860\nread pairs (86.0%) are in a barcode with an oligo" in page and "chimeric" not in page
    # the old aligner does not tell reads that fit several oligos, and its errors count some reads twice
    old = match | {"options": match["options"] | {"aligner": "minimap2-2.17", "reproduce_errors": True}, "reads": reads | {"ambiguous": 0}}
    page = render("LIB", {"match": old}, {})
    assert "a chimeric read counts once for each oligo" in page and "Fits several oligos" not in page and "Barcode outside" not in page
    assert "<h2>One check</h2>" in render("LIB", {"count": SUMMARIES["count"]}, {}) and "check</h2>" not in render("LIB", {"model": SUMMARIES["model"]}, {})


def test_reads_that_were_cut_by_position():
    """Only mentioned if there are any: it is an option that somebody has turned on."""
    match = SUMMARIES["match"] | {"reads": {"pairs": 1234567, "merged": 1200000, "cut_by_position": 6000},
                                  "options": {"missing_linker": "cut-by-position"}}
    page = render("LIB", {"match": match}, {})
    assert "0.5% of the merged reads have no recognisable barcode linker" in page and "cut-by-position" in page
    assert "barcode linker" not in render("LIB", SUMMARIES, {})


def test_barcodes_with_a_second_oligo():
    dictionary = {"barcodes_assigned": 9000, "barcodes_conflicting": 1000, "oligos_covered": 76, "second_oligo": {
        "similar": {"5": 11, "10": 12, "15": 13, "20": 14, "30": 15, "35": 16, "101": 17}, "similar_both_perfect": {"5": 31, "45": 32},
        "different": {"10": 21, "50": 22, "55": 23, "100": 24}}}
    options = {"max_second_share": 0.1, "max_similar_share": 0.3, "similar_within": 0.05, "attributes": None, "legacy_method": False}

    def page(**changed):
        return render("LIB", {"match": SUMMARIES["match"] | {"dictionary": dictionary, "options": options | changed}}, {})

    found = [[re.sub("<.*?>", "", cell) for cell in row] for row in rows(page()) if len(row) == 4]
    assert found[1:] == [["up to 10%", "23 0.23%", "31 0.31%", "21 0.21%"], ["10% to 20%", "27 0.27%", "0 0.00%", "0 0.00%"], ["20% to 30%", "15 0.15%", "0 0.00%", "0 0.00%"],
                         ["30% to 50%", "16 0.16%", "32 0.32%", "22 0.22%"], ["50% to 99%", "0 0.00%", "0 0.00%", "47 0.47%"], ["as many", "17 0.17%", "0 0.00%", "0 0.00%"]]  # fmt: skip

    def rule(page):
        return " ".join(re.sub("<.*?>", "", page[page.index("Two oligos are similar"):page.index("The others are left out")]).split())

    keeps = "A barcode keeps its main oligo if no other one has more than 10% of its reads (max_second_share)"
    alleles = "Two oligos are similar if at most 5% of their bases differ, like the alleles of a variant."
    unless = "if the two are similar and do not both match perfectly (max_similar_share)."
    assert rule(page()) == rule(page(attributes="mutants.tsv")) == f"{alleles} {keeps}, or 30% {unless}"
    old = {"legacy_method": True, "max_similar_share": 0.5}
    assert rule(page(**old)) == f"{alleles} {keeps}."
    assert rule(page(**old, attributes="mutants.tsv")) == f"Two oligos are similar if they are mutants of the same parent. {keeps}, or 50% {unless}"
    assert "second oligo" not in render("LIB", SUMMARIES, {})


def test_results_that_the_barcodes_support():
    cells = {name: dict(cell) for name, cell in SUMMARIES["model"]["cell_types"].items()}
    cells["K562"] |= {"active_supported_by_barcodes": 27}
    cells["K562"]["glm"] = cells["K562"]["glm"] | {"supported_by_barcodes": {"0.1": 6, "0.05": 4, "0.01": 2}}
    page = render("LIB", {"model": SUMMARIES["model"] | {"cell_types": cells}}, {})
    assert "supported by the barcodes" not in render("LIB", SUMMARIES, {})
    header, *found = [row for row in rows(page) if len(row) == 12]
    assert [i for i, title in enumerate(header) if title == "supported by the barcodes"] == [3, 7, 9, 11]
    assert found == [["K562", "77", "31", "27", "38", "17", "7", "6", "5", "4", "3", "2"], ["HepG2", "75", "29", "–", *["–"] * 8]]
    assert "reach the same FDR if the error is taken from leaving out one barcode" in page


def test_a_report_of_the_steps_that_ran():
    model = SUMMARIES["model"] | {"unstable_oligos": {"K562_activity": ["o1"]}}
    model["cell_types"] = {"K562": {k: v for k, v in model["cell_types"]["K562"].items() if k != "glm"}}
    page = render("LIB", {"model": model}, {})
    assert ["K562", "77", "31", "37", "16", "8", "6", "4"] in rows(page)
    assert "did not converge for 1 oligo; its estimate is less reliable" in page
    assert "read pairs" not in page and "barcodes counted" not in page and "Please check" not in page


def test_other_methods_in_the_report():
    def pair(b, r, both, only_a, only_b):
        return {"a": "MPRAmodel", "b": b, "pearson_r": r, "called_by_both": both, "only_a": only_a, "only_b": only_b}

    methods = {"methods": ["MPRAmodel", "mpralm", "MPRAnalyze"], "fdr": {"activity": 0.01, "skew": 0.1}, "cell_types": {"K562": {
        "activity": {"pairs": [pair("mpralm", 0.98765, 1111, 22, 33), pair("MPRAnalyze", None, 44, 55, 66), pair("x", 1, 1, 1, 1) | {"a": "mpralm"}]},
        "skew": {"pairs": [pair("mpralm", 0.5, 7, 8, 9)]}}},
        "emvars": {"K562": {"MPRAmodel": {"called": 1234, "supported": 600}, "mpralm": {"called": 7, "supported": None}}, "HepG2": {}}}  # fmt: skip
    page = render("LIB", {"model": SUMMARIES["model"], "methods": methods}, {})
    assert [row for row in rows(page) if len(row) == 7][1:] == [
        ["K562", "active, FDR 0.01", "mpralm", "0.988", "1,111", "22", "33"],
        ["K562", "active, FDR 0.01", "MPRAnalyze", "–", "44", "55", "66"],
        ["K562", "allelic skew, FDR 0.1", "mpralm", "0.500", "7", "8", "9"],
    ]
    assert [row for row in rows(page) if "emVars, mpralm" in row or "1,234 (600)" in row] == [
        ["Cell type", "emVars, MPRAmodel", "emVars, mpralm", "emVars, MPRAnalyze"], ["K562", "1,234 (600)", "7", "–"]]  # fmt: skip
    assert "emVar" not in render("LIB", {"methods": methods | {"emvars": {"K562": {}}}}, {})
    assert "with other methods" not in render("LIB", SUMMARIES, {})
