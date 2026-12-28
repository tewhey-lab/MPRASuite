"""Small adversarial inputs for the matching step, each aimed at one property of the original code.

`all_cases()` builds them; regenerate.py stores every case under tests/golden/pipeline/micro/NAME together
with what each old version makes of it. Add a case here when a bug or a surprise turns up.

`v2` states what the v2 preset must report. It is derived by hand from the input and the rules in
docs/COMPATIBILITY.md, not copied from a run. So is `corrected`, for cases that show an error: what the presets of the old
versions must report without `--reproduce-errors`. All barcodes that it does not mention must stay as the old version has them.
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np
from mprasuite.simulate import (
    ADAPTER_1,
    ADAPTER_2,
    ATTRIBUTES,
    END_LINKER,
    LINKER,
    SATMUT_ATTRIBUTES,
    revcomp,
)

from legacy import Layout

READ_LENGTH = 150


@dataclass
class Case:
    name: str
    why: str
    reference: dict[str, str]
    parents: dict[str, str] | None = None  # oligo -> sat_ref_parent; given, saturation mode is used
    layout: Layout = field(default_factory=Layout)
    # Why the old presets are not asked to reproduce this output, for outputs nobody can use.
    not_reproduced: str = ""
    # What the v2 preset must report: {barcode: {dictionary field: value}}, or None for no such barcode.
    v2: dict[str, dict | None] = field(default_factory=dict)
    # The same for the presets of the old versions, where an error of the old version is left out.
    corrected: dict[str, dict | None] = field(default_factory=dict)
    reads: list[tuple[str, str, str, str, str]] = field(default_factory=list)  # name, R1, quality, R2, quality

    def add(self, barcode, oligo, n=1, *, linker=LINKER, end=END_LINKER, comment=" 1:N:0:ACGT", swap=False, edit=None):
        """Add n read pairs from one amplicon. `edit` may change [R1, quality, R2, quality]."""
        amplicon = barcode + linker + revcomp(oligo) + end
        r1, r2 = amplicon[:READ_LENGTH], revcomp(amplicon)[:READ_LENGTH]
        for _ in range(n):
            pair = [r1, "F" * len(r1), r2, "F" * len(r2)]
            if edit:
                edit(pair)
            if swap:
                pair = pair[2:] + pair[:2]
            self.reads.append((f"read{len(self.reads) + 1}{comment}", *pair))
        return self

    def write(self, directory: Path):
        directory.mkdir(parents=True, exist_ok=True)
        for mate, (seq, qual) in {"R1": (1, 2), "R2": (3, 4)}.items():
            lines = (f"@{read[0].replace(' 1:', f' {mate[1]}:')}\n{read[seq]}\n+\n{read[qual]}\n" for read in self.reads)
            (directory / f"{mate}.fastq").write_text("".join(lines))
        (directory / "reference.fa").write_text("".join(f">{k}\n{v}\n" for k, v in self.reference.items()))
        if self.parents is not None:
            columns = ATTRIBUTES + SATMUT_ATTRIBUTES
            rows = [{**dict.fromkeys(columns, "NA"), "ID": oligo, "strand": "fwd", "sat_ref_parent": parent}
                    for oligo, parent in self.parents.items()]
            lines = [columns, *([row[c] for c in columns] for row in rows)]
            (directory / "attributes.tsv").write_text("".join("\t".join(line) + "\n" for line in lines))
        described = {"why": self.why, "satmut": self.parents is not None, "layout": asdict(self.layout),
                     "not_reproduced": self.not_reproduced, "v2": self.v2, "corrected": self.corrected}
        (directory / "case.json").write_text(json.dumps(described, indent=2) + "\n")


_rng = np.random.RandomState(20221220)


def _seq(n: int) -> str:
    return "".join("ACGT"[i] for i in _rng.randint(0, 4, n))


def substitute(seq: str, *positions: int) -> str:
    """Change the bases at the given 0-based positions: A>C, C>G, G>T, T>A."""
    bases = list(seq)
    for p in positions:
        bases[p] = {"A": "C", "C": "G", "G": "T", "T": "A"}[bases[p]]
    return "".join(bases)


def edit_distance(a: str, b: str) -> int:
    row = list(range(len(b) + 1))
    for i, x in enumerate(a, start=1):
        previous, row[0] = row[0], i
        for j, y in enumerate(b, start=1):
            previous, row[j] = row[j], min(row[j] + 1, row[j - 1] + 1, previous + (x != y))
    return row[-1]


OLIGOS = {name: _seq(200) for name in ("oligoA", "oligoB", "oligoC", "oligoD")}
A, B, C, D = OLIGOS.values()
BARCODES = sorted(_seq(20) for _ in range(40))
LAST = "TTTTTTTTTTTTTTTTTTAC"  # sorts after every barcode above


def all_cases() -> list[Case]:
    cases = []

    def new(name, why, **options) -> Case:
        options.setdefault("reference", OLIGOS)
        cases.append(Case(name, why, **options))
        return cases[-1]

    b = BARCODES
    perfect = {"flag": "0", "error": "0.000", "cigar": "200="}

    new("clean", "Error-free reads of three barcodes: every version must agree.",
        v2={b[0]: {"oligos": "oligoA", "counts": "2", **perfect}, b[2]: {"oligos": "oligoC", "counts": "1", **perfect}},
        ).add(b[0], A, 2).add(b[1], B, 3).add(b[2], C)

    destroyed = substitute(LINKER, 1, 2, 4)
    new("missing_linker", "A read without TCTAGA takes the linker position of the read before it (up to v1.0.2). "
        "The second read inherits position 21, so its barcode is shifted by one base; the fourth inherits 20. v2 finds the linker by "
        "its other bases.",
        v2={b[0]: None, ("G" + b[0])[:20]: {"oligos": "oligoA", "counts": "1", **perfect}, b[1][1:] + destroyed[0]: None,
            **{code: {"oligos": oligo, "counts": "1", **perfect} for code, oligo in zip(b[1:4], ("oligoB", "oligoC", "oligoD"))}},
        corrected={b[0]: None, ("G" + b[0])[:20]: {"oligos": "oligoA", "counts": "1", **perfect}, b[1]: None,
                   b[1][1:] + destroyed[0]: None, b[3]: None},
        ).add("G" + b[0], A).add(b[1], B, linker=destroyed).add(b[2], C).add(b[3], D, linker=destroyed)

    new("missing_linker_first", "The first read has no TCTAGA, so the initial linker position (20) is used. v2 finds the linker by its "
        "other bases.",
        v2={b[0]: {"oligos": "oligoA", "counts": "1", **perfect}, b[1]: {"oligos": "oligoB", "counts": "2", **perfect}},
        corrected={b[0]: None},
        ).add(b[0], A, linker=destroyed).add(b[1], B, 2)

    new("linker_error", "One wrong base in TCTAGA. The old scripts treat the read as having no linker; v2 accepts it, "
        "because the barcode and the oligo are where they should be.",
        v2={b[0]: {"oligos": "oligoA", "counts": "2", **perfect}, b[1]: {"oligos": "oligoB", "counts": "2", **perfect},
            b[2]: {"oligos": "oligoC", "counts": "2", **perfect}},
        corrected={b[0]: {"oligos": "oligoA", "counts": "1", **perfect}, b[1]: None},  # such reads have no linker, and are rejected
        ).add(b[0], A).add(b[0], A, linker=substitute(LINKER, 3)).add(b[1], B, 2, linker=substitute(LINKER, 5)).add(b[2], C, 2)

    named = {b[0]: {"oligos": "oligoA", "counts": "2", **perfect}, b[1]: {"oligos": "oligoB", **perfect}}
    new("no_header_comment", "awk takes field 3 as the barcode, counting the read name and its comment as two. Without a "
        "comment that is the oligo sequence.", not_reproduced="barcodes are replaced by oligo sequences", v2=named,
        ).add(b[0], A, 2, comment="").add(b[1], B, comment="")
    new("two_header_comments", "As no_header_comment: with two words after the read name, field 3 is the second word.",
        not_reproduced="barcodes are replaced by a part of the read name", v2=named,
        ).add(b[0], A, 2, comment=" 1:N:0:ACGT sample7").add(b[1], B, comment=" 1:N:0:ACGT sample7")

    new("last_record_same_oligo", "Ct_seq.pl gives the last record of the sorted file the error, CIGAR, tag and position "
        "of the record before it. Here the last record (200=) is the better alignment of the two, which is lost.",
        v2={LAST: {"oligos": "oligoA", "counts": "2", **perfect}}, corrected={LAST: {"oligos": "oligoA", "counts": "2", **perfect}},
        ).add(b[0], B).add(LAST, A).add(LAST, substitute(A, 100))

    new("last_record_other_oligo", "As last_record_same_oligo, but the last record belongs to another oligo of the same "
        "barcode, which is then reported with the first oligo's alignment.",
        v2={LAST: {"flag": "1", "counts": "1,1"}},
        corrected={LAST: {"flag": "1", "oligos": "oligoB,oligoA", "counts": "1,1", "error": "0.000,0.010"}}).add(b[0], C).add(LAST, B).add(LAST, substitute(A, 60, 90))

    new("last_record_alone", "The last record has a barcode of its own and is reported correctly.",
        v2={LAST: {"oligos": "oligoB", "error": "0.005"}}).add(b[0], A, 2).add(LAST, substitute(B, 100))

    new("single_record", "Ct_seq.pl prints nothing for a file of one record.",
        not_reproduced="the only barcode is missing", v2={b[0]: {"oligos": "oligoA", "counts": "1", **perfect}},
        ).add(b[0], A)

    ties = new("score_ties", "Two alignments of one barcode have the same error. The first in `sort -k2` order is reported, "
               "which depends on the locale: 9=1X190= comes before 95=1X104= in en_US.UTF-8 and after it in C.",
               v2={**{code: {"oligos": "oligoA" if i % 2 == 0 else "oligoB", "counts": "2", "error": "0.005"}
                      for i, code in enumerate(b[:10])}, b[10]: {"oligos": "oligoC", "counts": "3", "error": "0.005"}})
    for i, (one, two) in enumerate([(9, 95), (10, 105), (3, 35), (19, 195), (99, 100)]):
        ties.add(b[2 * i], substitute(A, one)).add(b[2 * i], substitute(A, two))
        ties.add(b[2 * i + 1], substitute(B, two)).add(b[2 * i + 1], substitute(B, one))
    ties.add(b[10], C[:50] + C[51:]).add(b[10], substitute(C, 50)).add(b[10], C[:50] + "A" + C[50:])

    near = substitute(A, 50)  # like ref and alt, one base apart
    new("mapq_ties", "Two reads of one barcode align to the same oligo with the same error but different mapping quality, "
        "which sorts before the CIGAR string, and as text: 15 comes before 3.", reference={**OLIGOS, "oligoA2": near},
        v2={b[0]: {"oligos": "oligoA", "counts": "2", "error": "0.005"}, b[1]: {"oligos": "oligoA2", "counts": "2", "error": "0.005"},
            b[2]: {"oligos": "oligoA,oligoA2", "counts": "1,1", "flag": "1", "error": "0.000,0.005"}},
        corrected={b[2]: {"oligos": "oligoA,oligoA2", "counts": "1,1", "flag": "1", "error": "0.000,0.005"}},  # last record
        ).add(b[0], substitute(A, 51)).add(b[0], substitute(A, 100)).add(b[1], substitute(near, 49)).add(
        b[1], substitute(near, 180)).add(b[2], substitute(A, 50, 51)).add(b[2], A)

    between = new("equal_alignments", "Reads exactly between two oligos align equally well to both. minimap2 then chooses by a "
                  "hash of the query name, which is READ#BARCODE; the choice must not depend on anything else. v2 names neither.",
                  reference={**OLIGOS, "oligoA2": near},
                  v2={code: {"oligos": "*", "counts": "1", "flag": "2", "error": "0.005"} for code in b[:16]})
    third = next(base for base in "ACGT" if base not in (A[50], near[50]))
    for barcode in b[:16]:
        between.add(barcode, A[:50] + third + A[51:])

    twins = new("identical_oligos", "Two oligos of the library have the same sequence. The old code gave each of their reads to one "
                "of them, by the same hash as in equal_alignments; v2 gives them one entry.",
                reference={**OLIGOS, "twin": A}, v2={code: {"oligos": "(oligoA;twin)", "counts": "2", **perfect} for code in b[:8]})
    for barcode in b[:8]:
        twins.add(barcode, A, 2)

    new("contained_oligos", "Some oligos are a part of another one, such as the shorter allele of a deletion near the end. All "
        "their bases match the longer one as well. The old code then took either; v2 compares whole oligos.",
        reference={**OLIGOS, "shorter": A[:199], "inner": A[10:190]},
        v2={b[0]: {"oligos": "oligoA", "counts": "3", **perfect}, b[1]: {"oligos": "shorter", "counts": "3", "error": "0.000", "flag": "0"},
            b[2]: {"oligos": "inner", "counts": "3", "error": "0.000", "flag": "0"}},
        # the last record keeps its own alignment: 19 of 199 bases are missing
        corrected={b[2]: {"oligos": "oligoA,shorter", "counts": "2,1", "error": "0.100,0.095", "flag": "1"}},
        ).add(b[0], A, 3).add(b[1], A[:199], 3).add(b[2], A[10:190], 3)

    foreign = _seq(200)
    new("unmapped", "An unmapped read counts as the oligo `*` with error 1, and collides like any other oligo.",
        v2={b[0]: {"oligos": "*", "counts": "2", "flag": "2", "error": "1.000"},
            b[1]: {"oligos": "oligoA,*", "counts": "5,1", "flag": "1", "error": "0.000,1.000"},
            b[2]: {"oligos": "oligoB", "counts": "10", "reads": "11", **perfect},
            b[3]: {"oligos": "*", "counts": "10", "reads": "11", "flag": "2"}},
        ).add(b[0], foreign, 2).add(b[1], A, 5).add(b[1], foreign).add(b[2], B, 10).add(b[2], foreign).add(
        b[3], foreign, 10).add(b[3], C)

    new("supplementary", "A chimeric read has a primary and a supplementary alignment. Both are counted, so one read "
        "adds two to the barcode, even when both halves come from the same oligo. v2 counts every read once, for "
        "the oligo that most of it comes from.",
        v2={b[0]: {"reads": "1", "flag": "2"}, b[1]: {"oligos": "oligoA", "counts": "4", "reads": "4", **perfect},
            b[2]: {"reads": "1", "flag": "2"}, b[3]: {"oligos": "oligoD", "counts": "2", **perfect}},
        corrected={b[0]: {"counts": "1", "reads": "1", "flag": "2"}, b[1]: {"oligos": "oligoA", "counts": "4", "reads": "4", **perfect},
                   b[2]: {"oligos": "oligoD", "counts": "1", "reads": "1", "flag": "2"}},
        ).add(b[0], A[:100] + B[100:]).add(b[1], A[:120] + C[120:]).add(b[1], A, 3).add(b[2], D[100:] + D[:100]).add(b[3], D, 2)

    ratios = new("collision_ratio", "The minor oligo of a barcode is dropped if it has at most 10% of the reads of the "
                 "major one. Exactly 10% is dropped, a tie is kept. The total keeps the dropped reads.")
    mixtures = {(10, 1): True, (9, 1): False, (20, 2): True, (19, 2): False, (30, 3): True, (29, 3): False, (4, 4): False,
                (3, 3, 3): False, (10, 1, 1): True, (10, 1, 2): False, (11, 1): True}  # reads of A, B, C: is A reported?
    for barcode, (reads, resolved) in zip(b, mixtures.items()):
        ratios.v2[barcode] = {"flag": "0" if resolved else "1", "reads": str(sum(reads)),
                              "counts": str(reads[0]) if resolved else ",".join(map(str, sorted(reads, reverse=True)))}
        for oligo, n in zip((A, B, C), reads):
            ratios.add(barcode, oligo, n)

    a1, a2 = substitute(A, 50), substitute(A, 100)
    satmut = new("satmut_ratio", "In saturation mode the limit is 50% between mutants of one parent, unless both align "
                 "without errors; else 10%. Oligos without a parent (NA) count as mutants of one parent in v1.0.2, "
                 "and as unrelated in the dev version. Exactly 10% and 50% are dropped. v2 has the limit "
                 "of 30% instead of 50%, and sees from the sequences who is related.",
                 reference={"m0": A, "(m50;B2)": a1, "m100": a2, "n0": C, "oligoB": B, "oligoD": D},
                 parents={"m0": "P", "m50": "P", "B2": "Q", "m100": "P", "n0": "Q", "oligoB": "NA", "oligoD": "NA"})
    pairs = [  # major oligo, minor oligo, reads, does v2 report the major one?
        (A, a2, (10, 1), True), (A, a2, (9, 1), False),                                     # same parent, both perfect
        (A, substitute(a2, 30), (10, 5), False), (A, substitute(a2, 30), (10, 6), False),   # same parent, minor imperfect
        (substitute(A, 30), a2, (20, 10), False), (substitute(A, 30), a2, (20, 11), False), # same parent, major imperfect
        (A, substitute(C, 30), (10, 1), True), (A, substitute(C, 30), (10, 2), False),      # different parents
        (B, substitute(D, 30), (10, 1), True), (B, substitute(D, 30), (10, 5), False),      # no parent
        (B, substitute(D, 30), (10, 6), False),
        # one of the two ids that share the sequence has the parent: unrelated in the old rule, similar in v2
        (A, substitute(a1, 30), (10, 1), True), (A, substitute(a1, 30), (10, 3), True),
        (A, foreign, (10, 1), True), (A, foreign, (10, 2), False), (A, substitute(a2, 30), (3, 3), False),
    ]
    for barcode, (major, minor, reads, resolved) in zip(b, pairs):
        satmut.add(barcode, major, reads[0]).add(barcode, minor, reads[1])
        satmut.v2[barcode] = {"flag": "0" if resolved else "1", "reads": str(sum(reads)),
                              "counts": str(reads[0]) if resolved else ",".join(map(str, reads))}
    satmut.corrected[b[9]] = {"flag": "1", "oligos": "oligoB,oligoD", "counts": "10,5", "reads": "15"}  # no parent: unrelated

    sized = [barcode[:n] if n <= 20 else "ACG"[:n - 20] + barcode for n, barcode in zip(range(17, 24), b)]
    lengths = new("barcode_length", "The linker is searched from position 18 to 22. A shorter barcode is completed with linker "
                  "bases; a longer one loses its first bases, although the counting step reads the first 20, so that it is never "
                  "counted. v2 finds the linker anywhere, and reports the first 20 bases, as the counting step sees them.",
                  v2={(barcode + LINKER)[:20]: {"oligos": "oligoA", "counts": "2", **perfect} for barcode in sized},
                  # 17 and 23 bases: no linker is found, and the last position, 20 or 22, is used
                  corrected={(sized[0] + LINKER)[:20]: None, sized[6][2:22]: None}
                  | {barcode[-20:]: None for barcode in sized[4:6]}  # 21 and 22 bases
                  | {barcode[:20]: {"oligos": "oligoA", "counts": "2", **perfect} for barcode in sized[4:6]})
    for barcode in sized:
        lengths.add(barcode, A, 2)

    marks = new("oligo_landmarks", "The oligo starts after AGTG, else after A..G, else at a fixed distance, and ends before "
                "CGTC, else at a fixed distance. AGTG may also occur by chance just before its place. The fixed distance to the "
                "start was four bases short in the old code. v2 aligns the whole linkers. With TGCA at the end of the linker, two "
                "missing bases explain more than three wrong ones, and CA is taken for a part of the oligo.",
                v2={**{code: {"oligos": "oligoB", "counts": "1", **perfect} for code in b[:7]},
                    b[2]: {"oligos": "oligoB", "error": "0.010"},
                    b[7]: {"oligos": "oligoB", "error": "0.005"}, b[8]: {"oligos": "oligoB", "error": "0.005"}},
                # neither AGTG nor A..G: the fixed distance is right now
                corrected={b[0]: {"oligos": "oligoB", "counts": "1", **perfect}})
    for barcode, linker, end in zip(b, (LINKER[:34] + "AGTC", LINKER[:34] + "ACCG", LINKER[:34] + "TGCA",
                                        LINKER[:33] + LINKER[34:], LINKER[:34] + "C" + LINKER[34:], LINKER[:30] + "AGTGAGTG",
                                        LINKER, LINKER, LINKER),
                                    (END_LINKER,) * 6 + ("CGAC" + END_LINKER[4:], END_LINKER[1:], "A" + END_LINKER)):
        marks.add(barcode, B, linker=linker, end=end)

    sizes = new("oligo_length", "Oligos of 50 to 210 bases are accepted. The merged read must have 100 bases.",
                v2={b[0]: None, b[1]: None, b[2]: {"counts": "2", "flag": "2"}, b[3]: {"counts": "2", "flag": "2"},
                    b[4]: {"oligos": "oligoA", "counts": "2", "flag": "0", "error": "0.045"},
                    b[5]: {"oligos": "oligoA", "counts": "2", "flag": "0", "error": "0.050"}, b[6]: None})
    insert = _seq(14)
    for barcode, oligo in zip(b, (A[:26], A[:49], A[:50], A[:51], A[:100] + insert[:9] + A[100:],
                                  A[:100] + insert[:10] + A[100:], A[:100] + insert[:11] + A[100:])):
        sizes.add(barcode, oligo, 2)

    def edit(mate, position, base, quality):
        def apply(pair):
            for k, value in ((2 * mate, base), (2 * mate + 1, quality)):
                pair[k] = pair[k][:position] + value + pair[k][position + len(value):]
        return apply

    uncalled = new("uncalled_bases", "N in the barcode is kept, N in the linker hides it, N in the oligo is a mismatch; in the "
                   "overlap the called base wins whatever its quality. v2 rejects the first and accepts the second.",
                   v2={b[0]: {"oligos": "oligoC", "counts": "1", **perfect}, b[0][:3] + "N" + b[0][4:]: None,
                       **{code: {"oligos": "oligoC", "counts": "2", **perfect} for code in b[1:8]}},
                   corrected={b[0][:3] + "N" + b[0][4:]: None, b[1]: {"oligos": "oligoC", "counts": "1", **perfect},
                              b[7]: {"oligos": "oligoC", "counts": "2", **perfect}})  # last record
    for barcode, (mate, position, n) in zip(b, ((0, 3, 1), (0, 22, 1), (0, 70, 4), (0, 54, 4), (0, 140, 2), (1, 140, 2),
                                                (1, 0, 1), (1, 30, 12))):
        uncalled.add(barcode, C, edit=edit(mate, position, "N" * n, "#" * n)).add(barcode, C)

    overlap = new("overlap_consensus", "Where the mates disagree FLASH2 takes the base of higher quality, and that of mate 2 "
                  "if the qualities are equal.",
                  v2={code: {"oligos": "oligoD", "counts": "1", "error": error}
                      for code, error in zip(b, ("0.000", "0.000", "0.005", "0.000", "0.005", "0.005"))})
    r1_base = (b[0] + LINKER + revcomp(D))[135]
    wrong = substitute(r1_base, 0)
    for barcode, (mate, quality) in zip(b, ((0, "#"), (0, "F"), (0, "G"), (1, "#"), (1, "F"), (1, "G"))):
        position = 135 if mate == 0 else 274 - 1 - 135
        overlap.add(barcode, D, edit=edit(mate, position, wrong if mate == 0 else revcomp(wrong), quality))

    repeat = D[:80] + "ACACACACAC" * 7 + D[150:]
    unit = _seq(12)
    tandem = (unit * 17)[:200]
    new("overlap_repeats", "Repeats in the 26-base overlap give several ways to join the mates; the one with the lowest "
        "mismatch density wins, then the lowest quality of the mismatches, then the longest overlap. An overlap of nothing "
        "but repeats is joined wrongly, in v2 too.",
        v2={b[0]: {"flag": "2"}, b[2]: {"oligos": "polyA", "flag": "0"}, b[3]: {"oligos": "dinucleotide", "flag": "0", "error": "0.005"}},
        reference={**OLIGOS, "dinucleotide": repeat, "tandem12": tandem, "polyA": D[:90] + "A" * 50 + D[140:]},
        ).add(b[0], repeat, 2).add(b[1], tandem, 2).add(b[2], D[:90] + "A" * 50 + D[140:], 2).add(
        b[3], substitute(repeat, 112)).add(b[4], substitute(tandem, 95))

    short = _seq(60)  # fragment of 134 bases: both reads run into the adapters, and read 2 starts left of read 1

    def with_adapters(mate, position, base, quality, other_quality, shifted_quality):
        """`mate` has the wrong `base` with `quality` at `position` of the fragment, the other one is right. FLASH2 takes the
        quality of read 2 from a place that is off by the 16 bases that stick out; that place gets `shifted_quality`."""
        def apply(pair):
            pair[:] = [pair[0] + ADAPTER_1[:16], pair[1] + "F" * 16, pair[2] + ADAPTER_2[:16], pair[3] + "F" * 16]
            at = (position, 134 - 1 - position)
            for k, value in ((mate, quality), (1 - mate, other_quality)):
                pair[2 * k + 1] = pair[2 * k + 1][:at[k]] + value + pair[2 * k + 1][at[k] + 1:]
            pair[2 * mate] = pair[2 * mate][:at[mate]] + base + pair[2 * mate][at[mate] + 1:]
            pair[3] = pair[3][:at[1] + 16] + shifted_quality + pair[3][at[1] + 17:]
        return apply

    inside = (b[0] + LINKER + revcomp(short))[90]
    new("short_fragment", "In a fragment shorter than the reads, FLASH2 decides mismatches with the qualities of the wrong "
        "positions of read 2. Here the better base loses in the old versions.", reference={**OLIGOS, "short": short},
        v2={code: {"oligos": "short", "counts": "1", "flag": "0", "error": "0.000"} for code in b[:3]},
        corrected={code: {"oligos": "short", "counts": "1", "flag": "0", "error": "0.000"} for code in b[:3]},
        ).add(b[0], short, edit=with_adapters(1, 90, revcomp(substitute(inside, 0)), "#", ":", "F")).add(
        b[1], short, edit=with_adapters(0, 90, substitute(inside, 0), ":", "F", "#")).add(
        b[2], short, edit=with_adapters(0, 90, inside, "F", "F", "F"))

    new("low_overlap_quality", "Pairs whose overlap has more than 25% mismatches are not joined.",
        v2={b[0]: {"oligos": "oligoA", "counts": "1", **perfect}, b[1]: None, b[2]: {"oligos": "oligoA", "counts": "1", **perfect}},
        ).add(b[0], A, edit=edit(0, 130, "ACGTAC", "FFFFFF")).add(b[1], A, edit=edit(0, 126, "ACGTACGTACGT", "FFFFFFFFFFFF")).add(
        b[2], A)

    many = new("homopolymer_barcode", "A barcode without signal collects single reads of many oligos.",
               v2={"G" * 20: {"reads": "10", "flag": "1"}, b[0]: {"oligos": "oligoA", "counts": "1", **perfect}})
    for oligo in (A, B, C, D, foreign, substitute(A, 12), substitute(B, 100, 101, 102), C[:120], D[:60] + D[90:], near):
        many.add("G" * 20, oligo)
    many.add(b[0], A)

    damaged = [A[:1] + A[2:], A[:3] + A[5:], A[:100] + A[110:], A[:100] + A[111:], A[:100] + insert[:10] + A[100:], A + insert[:4],
               insert[:4] + A, A[:197], A[3:], A[:60] + A[61:120] + "G" + A[120:170] + A[172:], A[:150], A[50:]]
    indels = new("indels", "Insertions and deletions, alone and in runs, near the ends and inside: error, CIGAR and tag.")
    for barcode, oligo in zip(b, damaged):
        error = edit_distance(oligo, A) / 200
        indels.add(barcode, oligo)
        indels.v2[barcode] = {"counts": "1", "flag": "0" if error <= 0.05 else "2"}
        if error <= 0.05:
            indels.v2[barcode] |= {"oligos": "oligoA", "error": f"{error:.3f}"}

    swapped = new("orientation_1", "With barcode orientation 1 the merged read is reverse complemented first.",
                  layout=Layout(orientation=1),
                  v2={b[0]: {"oligos": "oligoA", "counts": "2", **perfect}, ("G" + b[1])[:20]: {"oligos": "oligoB", **perfect},
                      b[2]: {"oligos": "oligoC", "error": "0.005"}},
                  corrected={b[1]: None, ("G" + b[1])[:20]: {"oligos": "oligoB", "counts": "1", **perfect}})  # 21 bases
    swapped.add(b[0], A, 2, swap=True).add("G" + b[1], B, swap=True).add(b[2], substitute(C, 40), swap=True)

    new("other_layout", "A 16-base barcode, a 30-base linker and a 12-base end linker (options since v1.0.2).",
        layout=Layout(barcode_length=16, link_size=30, end_link_size=12),
        v2={b[0][:16]: {"oligos": "oligoA", "counts": "2", **perfect}, "G" + b[1][:15]: {"oligos": "oligoB", **perfect}},
        corrected={b[1][:16]: None, "G" + b[1][:15]: {"oligos": "oligoB", "counts": "1", **perfect}},  # 17 bases
        ).add(b[0][:16], A, 2, linker=LINKER[:26] + "AGTG", end=END_LINKER[:12]).add(
        "G" + b[1][:16], B, linker=LINKER[:26] + "AGTG", end=END_LINKER[:12])

    new("long_end_linker", "pull_barcodes.pl looks for CGTC in the last SIZE+2 bases if the end linker is shorter than 18 bases, "
        "but in the last SIZE-18 bases if it is longer, and so misses it.", layout=Layout(end_link_size=24),
        not_reproduced="the end linker stays on the oligo, which is then too long",
        v2={b[0]: {"oligos": "oligoA", "counts": "2", **perfect}},
        ).add(b[0], A, 2, end=END_LINKER + "ACGTACGT").add(b[1], C[:150], end=END_LINKER + "ACGTACGT")

    new("barcode_offset", "Three bases before the barcode (option of the dev version).", layout=Layout(barcode_offset=3),
        v2={b[0]: {"oligos": "oligoA", "counts": "2", **perfect}, b[1][:19] + "T": {"oligos": "oligoB", **perfect},
            ("G" + b[2])[:20]: {"oligos": "oligoC", **perfect}},
        corrected={b[2]: None, ("G" + b[2])[:20]: {"oligos": "oligoC", "counts": "1", **perfect}},  # 21 bases
        ).add("CAT" + b[0], A, 2).add("CAT" + b[1][:19], B).add("CAT" + "G" + b[2], C)
    return cases
