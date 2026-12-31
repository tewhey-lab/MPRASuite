"""Named behaviours. A preset is a flat dict of options; explicit options override it.

`v2` is the default. Every other preset is the method of an older release: its aligner, its rules and its statistics, but
without its errors. The option `reproduce_errors` puts the errors back, for results that are identical to those of the
release. `docs/COMPATIBILITY.md` explains each difference.
"""

from __future__ import annotations

# --- matching -------------------------------------------------------------------------------------
# The construct of OL26, OL31 and OL50
LINKER = "TCTAGAGGTTCGTCGACGCGATCGCAGGAGCCGCAGTG"
END_LINKER = "CGTCAAGCGGCCAGTT"
# What is said by a complete linker, and has to be given instead if only that much is known of it
LINKER_PARTS = {"linker": ("barcode_link", "oligo_link", "barcode_link_size"), "end_linker": ("end_oligo_link", "end_link_size")}

_MATCH_COMMON = {
    "barcode_orientation": 2,      # 2: barcode at the start of the merged read; 1: reverse complement first
    "barcode_length": 20,
    "barcode_offset": 0,           # 0-based start of the barcode in the oriented merged read
    "barcode_link": "TCTAGA",
    "oligo_link": "AGTG",
    "end_oligo_link": "CGTC",
    "barcode_link_size": 38,
    "end_link_size": 16,
    "min_sequence": 100,
    "min_oligo": 50,
    "max_oligo": 210,
    "read_length": 250,
    "fragment_length": 274,
    "fragment_sd": 25,
    "min_overlap": 10,
    "max_error": 0.05,
    # Barcodes with several oligos: how many reads another one may have, as a share of those of the main oligo
    "max_second_share": 0.1,
    "max_similar_share": 0.3,      # the same for oligos that are similar to the main one, unless both match perfectly
    "similar_within": 0.05,        # oligos are similar if at most this fraction of their bases differs
}

_MATCH_V2 = {
    **_MATCH_COMMON,
    "linker": LINKER,              # all bases between barcode and oligo, aligned to the read; "": look for its ends
    "end_linker": END_LINKER,      # the same for the bases after the oligo
    "missing_linker": "reject",    # a read without the barcode linker is left out; "cut-by-position" keeps it
    "aligner": "exact-first",      # exact oligo lookup, then minimap2 with ambiguity detection
    "tag": "cs",
    "legacy_method": False,        # True: the rules of the Perl scripts for linkers, and for which oligos are similar
    "reproduce_errors": False,     # True: also the errors of the Perl scripts and of FLASH2 2.2.00
    "na_parents_are_one_family": False,
    "gzip": True,
}

# The old scripts had this limit in saturation mutagenesis only, for mutants of the same parent
_LEGACY_SIMILAR_SHARE = 0.5
_MATCH_LEGACY = {**_MATCH_V2, "linker": "", "end_linker": "", "max_similar_share": _LEGACY_SIMILAR_SHARE, "aligner": "minimap2-2.17",
                 "legacy_method": True, "gzip": False}
_MATCH_ENCODE = {**_MATCH_LEGACY, "fragment_sd": 20, "tag": "md"}

# --- counting -------------------------------------------------------------------------------------
_COUNT_V2 = {
    "barcode_orientation": 2,      # 2: barcode at the start of the read; 1: end of the reverse complement
    "barcode_length": 20,
    "barcode_offset": 0,
    "max_error": 0.05,
    "legacy_stats": False,         # layout of the old .stats and .counts files
    "reproduce_errors": False,     # wrong numbers in .stats
    "gzip": True,
}
_COUNT_LEGACY = {**_COUNT_V2, "legacy_stats": True, "gzip": False}

# --- modelling ------------------------------------------------------------------------------------
_MODEL_V2 = {
    "method": "ss",
    "cutoff": 0.01,
    "correction": "BH",
    # An allele counts as active only from this many doublings, in either direction, as well as the cutoff. With the
    # p-value alone, 0.4% to 55% of the negative controls of the libraries measured are active; at one doubling, 0.0%
    # to 6.1%. 0 turns the floor off, which is what every earlier release did.
    "activity_fold": 1.0,
    "ttest": True,
    "glm": True,
    "glm_design": "interaction",   # ~ material + allele + material:allele
    "paired": True,                # ~ material + material:sample + material:allele: both alleles were measured in every replicate
    "glm_suffix": "emVAR_glm",
    "ttest_suffix": "emVAR_ttest",
    "legacy_method": False,        # True: the statistics of MPRAmodel.R
    "reproduce_errors": False,     # True: also its errors
}
_MODEL_LEGACY = {**_MODEL_V2, "paired": False, "legacy_method": True, "activity_fold": 0.0}
# MPRAmodel v1.0.3.0: ~ material + material:allele with size factors fixed at 1
_MODEL_1030 = {
    **_MODEL_LEGACY,
    "glm_design": "nested",
    "glm_suffix": "DE_ase",
    "ttest_suffix": "emVAR",
}

PRESETS = {
    "v2": {"match": _MATCH_V2, "count": _COUNT_V2, "model": _MODEL_V2},
    "mprasuite-dev": {"match": _MATCH_LEGACY, "count": _COUNT_LEGACY, "model": _MODEL_LEGACY},
    "mprasuite-1.0": {"match": _MATCH_LEGACY, "count": _COUNT_LEGACY, "model": _MODEL_LEGACY},
    "encode-2022-09": {
        "match": _MATCH_ENCODE,
        "count": _COUNT_LEGACY,
        # the released variant files pair the alleles by replicate, although their names do not say so
        "model": {**_MODEL_1030, "glm_design": "paired"},
    },
    "encode-2022-12": {
        "match": _MATCH_ENCODE,
        "count": _COUNT_LEGACY,
        "model": {**_MODEL_LEGACY, "paired": True},
    },
    "encode-2023-02": {
        "match": {**_MATCH_ENCODE, "tag": "cs"},
        "count": _COUNT_LEGACY,
        "model": {**_MODEL_LEGACY, "method": "ssn"},  # negative controls: ctrl_neg-Yu-ORF
    },
}

# What `reproduce_errors` changes besides itself: errors that only some releases had
_CARRIED_OVER = {"missing_linker": "reuse-previous"}
_ONE_FAMILY = {"na_parents_are_one_family": True}
ERRORS = {
    "mprasuite-dev": {},
    "mprasuite-1.0": {"match": _CARRIED_OVER},
    "encode-2022-09": {"match": {**_CARRIED_OVER, **_ONE_FAMILY}},
    "encode-2022-12": {"match": {**_CARRIED_OVER, **_ONE_FAMILY}},
    # Reads show that the script behind this release cut reads without a linker where it should have been
    "encode-2023-02": {"match": {"missing_linker": "cut-by-position", **_ONE_FAMILY}},
}

# ENCODE experiments. Each is one cell type of a library
ALIASES = {
    **dict.fromkeys(["ENCSR753ZRI", "ENCSR645XWQ", "ENCSR410EJE", "ENCSR222QJT", "ENCSR505LQA"], "encode-2022-09"),  # OL31
    **dict.fromkeys(["ENCSR554UKK", "ENCSR443ZPY", "ENCSR386XIB"], "encode-2022-09"),  # OL41
    **dict.fromkeys(["ENCSR833BYO", "ENCSR873QHK", "ENCSR579QGV"], "encode-2022-09"),  # OL42
    "ENCSR971PLA": "encode-2022-09",  # OL41 and OL42 together
    **dict.fromkeys(["ENCSR274WZF", "ENCSR811QES", "ENCSR888DPV", "ENCSR856SQG", "ENCSR587IBO"], "encode-2022-12"),  # OL26
    **dict.fromkeys(["ENCSR909JVP", "ENCSR694VUM"], "encode-2023-02"),  # OL50
}


def resolve(name: str) -> str:
    """Return the canonical preset name for a preset or ENCODE accession."""
    canonical = ALIASES.get(name, name)
    if canonical not in PRESETS:
        known = ", ".join([*PRESETS, *ALIASES])
        raise ValueError(f"unknown preset {name!r}; choose one of: {known}")
    return canonical


def options(name: str, area: str, **overrides) -> dict:
    """Options of `area` ("match", "count" or "model") for a preset, with non-None overrides applied."""
    name = resolve(name)
    base = dict(PRESETS[name][area])
    if overrides.get("reproduce_errors"):
        if name not in ERRORS:
            raise ValueError(f"reproduce_errors needs the preset of an earlier release: {', '.join([*ERRORS, *ALIASES])}")
        base |= ERRORS[name].get(area, {})
    for key, value in overrides.items():
        if value is None:
            continue
        if key not in base:
            raise ValueError(f"unknown {area} option {key!r}")
        base[key] = value
    if area == "match":
        _settle_linkers(base, overrides)
        if overrides.get("max_similar_share") is None:
            if base["legacy_method"]:
                base["max_similar_share"] = _LEGACY_SIMILAR_SHARE
            # whoever raises the other limit wants to keep more barcodes, not fewer of these
            base["max_similar_share"] = max(base["max_similar_share"], base["max_second_share"])
    if base["reproduce_errors"] and not base.get("legacy_method", True):
        raise ValueError("reproduce_errors needs legacy_method: the errors belong to the method of an earlier release")
    if base["reproduce_errors"] and not base.get("legacy_stats", True):
        raise ValueError("reproduce_errors needs legacy_stats: the errors belong to the method of an earlier release")
    return base


def _settle_linkers(base: dict, overrides: dict) -> None:
    """Which of the two descriptions of a linker counts, the complete sequence or its ends and its size?"""
    for whole, parts in LINKER_PARTS.items():
        given = [part for part in parts if overrides.get(part) is not None]
        if overrides.get(whole):
            if given:
                raise ValueError(f"{whole} is the complete sequence, so leave out {' and '.join(given)}")
            if base["reproduce_errors"]:
                raise ValueError(f"reproduce_errors needs the rule of the release for linkers, so leave out {whole}")
        # The old method does not know complete linkers. And whoever describes another one than that of the preset has another library
        elif base.get("legacy_method") or not all(_is_part(base[whole], part, base[part]) for part in given):
            base[whole] = ""
        if sequence := base[whole]:
            ends = {"barcode_link": sequence[:6], "oligo_link": sequence[-4:], "end_oligo_link": sequence[:4]}
            base |= {part: ends.get(part, len(sequence)) for part in parts if part not in given}


def _is_part(sequence: str, part: str, value) -> bool:
    if part.endswith("_size"):
        return len(sequence) == value
    return sequence.endswith(value) if part == "oligo_link" else sequence.startswith(value)
