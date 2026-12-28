"""The presets of earlier releases are promises about released data. These tests tie them to the original sources."""

import re
from pathlib import Path

import pytest

from mprasuite import simulate
from mprasuite.presets import ALIASES, ERRORS, LINKER_PARTS, PRESETS, options, resolve

ROOT = Path(__file__).resolve().parents[2]
FROZEN = ROOT / "tests" / "legacy" / "frozen"
AREAS = ("match", "count", "model")
LEGACY = [name for name in PRESETS if name != "v2"]


def test_every_preset_defines_the_same_options():
    for area in AREAS:
        assert {name: sorted(PRESETS[name][area]) for name in PRESETS} == dict.fromkeys(PRESETS, sorted(PRESETS["v2"][area]))


def test_the_four_experiments_have_a_preset():
    assert {name: resolve(name) for name in ("ENCSR753ZRI", "ENCSR274WZF", "ENCSR811QES", "ENCSR909JVP")} == {
        "ENCSR753ZRI": "encode-2022-09", "ENCSR274WZF": "encode-2022-12", "ENCSR811QES": "encode-2022-12",
        "ENCSR909JVP": "encode-2023-02"}
    assert set(ALIASES.values()) <= set(PRESETS)


def test_unknown_names_are_refused_with_the_known_ones():
    with pytest.raises(ValueError, match="unknown preset 'v3'; choose one of: v2, .*ENCSR909JVP"):
        resolve("v3")
    with pytest.raises(ValueError, match="unknown match option 'barcode'"):
        options("v2", "match", barcode=20)


def test_explicit_options_override_a_copy():
    before = options("v2", "match")
    changed = options("v2", "match", barcode_length=16, tag=None)  # None: not given on the command line
    assert changed["barcode_length"] == 16 and changed["tag"] == before["tag"]
    assert options("v2", "match") == before, "an override leaked into the preset"
    assert options("v2", "match", barcode_offset=0, gzip=False)["gzip"] is False  # 0 and False are values, not "not given"


def wdl_defaults(path) -> dict[str, str]:
    """{input: default} of `Int? name = 5` and `String? name = "x"`; the workflow comes before its tasks."""
    found = re.findall(r'^\s*(?:Int|String)\? (\w+) = ("[^"]*"|\S+)', path.read_text(), re.MULTILINE)
    return {name: value.strip('"') for name, value in reversed(found)}


def test_dev_preset_has_the_defaults_of_the_dev_workflow():
    match, wdl = options("mprasuite-dev", "match"), wdl_defaults(ROOT / "legacy" / "MPRAmatch" / "MPRAmatch.wdl")
    names = {"read_len": "read_length", "min_overlap": "min_overlap", "frag_len": "fragment_length", "seq_min": "min_sequence",
             "enh_min": "min_oligo", "enh_max": "max_oligo", "bc_len": "barcode_length", "bc_link_size": "barcode_link_size",
             "end_link_size": "end_link_size", "barcode_orientation": "barcode_orientation", "barcode_link": "barcode_link",
             "oligo_link": "oligo_link", "end_oligo_link": "end_oligo_link"}
    assert {new: str(match[new]) for new in names.values()} == {new: wdl[old] for old, new in names.items()}
    assert match["barcode_offset"] == int(wdl["bc_offset"]) - 1  # the script takes a 1-based position
    count = wdl_defaults(ROOT / "legacy" / "MPRAcount" / "MPRAcount.wdl")
    assert options("mprasuite-dev", "count")["barcode_length"] == int(count["bc_len"])
    assert f"-A {options('mprasuite-dev', 'count')['max_error']}" in count["flags"]


@pytest.mark.parametrize("preset,wdl", [
    ("encode-2022-09", FROZEN / "MPRA_oligo_barcode_pipeline_v1.0.0" / "MPRAmatch.wdl"),
    ("encode-2022-12", FROZEN / "MPRA_oligo_barcode_pipeline_v1.0.0" / "MPRAmatch.wdl"),
    ("mprasuite-dev", ROOT / "legacy" / "MPRAmatch" / "MPRAmatch.wdl"),
])
def test_flash2_and_tag_options_are_those_of_the_workflow(preset, wdl):
    text, match = wdl.read_text(), options(preset, "match")
    flash = re.search(r"flash2 .*", text)[0]
    assert match["fragment_sd"] == int(re.search(r"-s (\d+)", flash)[1])
    assert re.search(r"-f (\S+)", flash)[1] in (str(match["fragment_length"]), "${frag_len}")
    assert (match["tag"] == "md") == ("--MD" in re.search(r"minimap2 .*", text)[0])


def linker_is_carried_over(scripts) -> bool:
    """Whether pull_barcodes.pl goes on with a read that has no linker, with the position of the last one."""
    text = (scripts / "pull_barcodes.pl").read_text()
    block = text[text.index("If the linker is not present"):text.index("barcode_start = ", text.index("If the linker is not present"))]
    return "next;" not in block


@pytest.mark.parametrize("preset,scripts", [
    ("encode-2022-09", FROZEN / "MPRA_oligo_barcode_pipeline_v1.0.0"), ("encode-2022-12", FROZEN / "MPRA_oligo_barcode_pipeline_v1.0.0"),
    ("mprasuite-1.0", FROZEN / "MPRA_oligo_barcode_pipeline_v1.0.2"),
    ("mprasuite-dev", ROOT / "legacy" / "MPRAmatch" / "scripts"),
])
def test_missing_linker_is_handled_like_in_the_script(preset, scripts):
    released = options(preset, "match", reproduce_errors=True)["missing_linker"]
    assert (released == "reuse-previous") == linker_is_carried_over(scripts)


def test_ol50_cut_reads_without_a_linker_at_the_expected_place():
    """Found in the released data: of 98 such reads that follow one with the linker at base 21, 92 were cut at base 20.
    No published version of the script does that."""
    assert options("encode-2023-02", "match", reproduce_errors=True)["missing_linker"] == "cut-by-position"


def test_complete_linkers():
    """Only v2 aligns them. They are those of the simulated reads, and agree with what the old scripts know of them."""
    v2 = options("v2", "match")
    assert (v2["linker"], v2["end_linker"]) == (simulate.LINKER, simulate.END_LINKER)
    for name in LEGACY:
        old = options(name, "match")
        assert old["linker"] == old["end_linker"] == ""
        for part in (part for parts in LINKER_PARTS.values() for part in parts):
            assert old[part] == v2[part], part
    # another one than ours is described by what is known of it. An option that is given with its default changes nothing
    assert options("v2", "match", end_link_size=20) == v2 | {"end_linker": "", "end_link_size": 20}
    assert options("v2", "match", **{part: v2[part] for parts in LINKER_PARTS.values() for part in parts}) == v2
    assert options("v2", "match", barcode_link="TCTAGAGG") == v2 | {"barcode_link": "TCTAGAGG"}
    # the old method looks for the ends only
    assert options("v2", "match", legacy_method=True) == v2 | {"legacy_method": True, "linker": "", "end_linker": "", "max_similar_share": 0.5}
    assert options("mprasuite-1.0", "match", linker=v2["linker"])["linker"] == v2["linker"]
    with pytest.raises(ValueError, match="needs the rule of the release for linkers, so leave out linker"):
        options("mprasuite-1.0", "match", reproduce_errors=True, linker=v2["linker"])
    with pytest.raises(ValueError, match="end_linker is the complete sequence, so leave out end_link_size"):
        options("v2", "match", end_linker="ACGTACGT", end_link_size=8)


def test_limits_for_a_second_oligo():
    """The limit for similar oligos is lower in v2 than in the old method. It is never below that for the others, unless somebody wants it."""
    def limits(name, **changed):
        found = options(name, "match", **changed)
        return found["max_second_share"], found["max_similar_share"]

    assert limits("v2") == (0.1, 0.3)
    assert limits("v2", max_second_share=0) == (0, 0.3) and limits("v2", max_second_share=0.5) == (0.5, 0.5)
    assert limits("v2", max_second_share=0.5, max_similar_share=0.2) == (0.5, 0.2) and limits("v2", max_similar_share=0) == (0.1, 0)
    assert limits("v2", legacy_method=True) == (0.1, 0.5) and limits("v2", legacy_method=True, max_similar_share=0.2) == (0.1, 0.2)
    for name in LEGACY:
        assert limits(name) == limits(name, reproduce_errors=True) == (0.1, 0.5), name


def test_no_preset_has_errors_unless_asked_for():
    for name in PRESETS:
        match = options(name, "match")
        assert match["missing_linker"] == "reject" and not match["na_parents_are_one_family"], name
        assert not any(options(name, area)["reproduce_errors"] for area in AREAS), name


def test_old_presets_keep_the_method_with_and_without_errors():
    assert not options("v2", "match")["legacy_method"] and not options("v2", "model")["legacy_method"]
    assert set(ERRORS) == set(LEGACY)
    for name in LEGACY:
        for errors in (False, True):
            chosen = {area: options(name, area, reproduce_errors=errors) for area in AREAS}
            assert chosen["match"]["legacy_method"] and chosen["model"]["legacy_method"], name
            assert chosen["match"]["aligner"] == "minimap2-2.17", name
            assert all(options["reproduce_errors"] == errors for options in chosen.values()), name
        # a value given explicitly wins over that of the release
        assert options(name, "match", reproduce_errors=True, missing_linker="reject")["missing_linker"] == "reject"


def test_errors_belong_to_an_earlier_release():
    with pytest.raises(ValueError, match="needs the preset of an earlier release: mprasuite-dev, .*ENCSR274WZF"):
        options("v2", "match", reproduce_errors=True)
    with pytest.raises(ValueError, match="reproduce_errors needs legacy_method"):
        options("mprasuite-dev", "model", reproduce_errors=True, legacy_method=False)


def test_model_presets_name_and_design():
    """Table names as in the submitted files listed in tests/encode/manifest.tsv, designs and normalisation as found
    by comparing those files with runs of the original code (see tests/encode/RESULTS.md)."""
    first, second, later = (options(name, "model") for name in ("encode-2022-09", "encode-2022-12", "encode-2023-02"))
    assert (first["glm_suffix"], first["ttest_suffix"], first["glm_design"], first["paired"]) == ("DE_ase", "emVAR", "paired", False)
    assert (second["glm_suffix"], second["paired"], second["method"]) == ("emVAR_glm", True, "ss")
    assert (later["glm_suffix"], later["glm_design"], later["paired"], later["method"]) == ("emVAR_glm", "interaction", False, "ssn")
    assert options("v2", "model")["paired"]  # both alleles are measured in every replicate
    assert all(options(name, "model")["cutoff"] == 0.01 for name in PRESETS)
    assert all(options(name, "model")[test] for name in PRESETS for test in ("ttest", "glm"))
    assert {name for name in PRESETS if options(name, "model")["method"] != "ss"} == {"encode-2023-02"}
