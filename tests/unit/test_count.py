"""Counting stage: count-barcodes, count-compile, sample sheets.

`expected_tables` restates the rules of the stage in plain Python. The property tests compare the
engine with it on random libraries full of the cases that matter: repeated dictionary rows, every flag,
error rates at the cutoff, uncalled bases, reads that end inside the barcode.
"""

import gzip
import itertools
import json
import random
from collections import Counter

import numpy as np
import pandas as pd
import pytest
from click.testing import CliRunner
from hypothesis import HealthCheck, given, settings
from hypothesis import strategies as st

from mprasuite.cli import main
from mprasuite.count.qc import replicate_correlation
from mprasuite.count.samples import Sample, read_samples
from mprasuite.count.stats import STATS_COLUMNS, log_text, stats_text

SAMPLES = [("plasmid_r1", "DNA"), ("K562_r1", "K562"), ("K562_r2", "K562"), ("HepG2_r1", "HepG2")]
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


# --- helpers --------------------------------------------------------------------------------------


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def dictionary_line(barcode, oligo="oligo", flag=0, error="0.000", tag="200"):
    return "\t".join([barcode, oligo, "1", "1", str(flag), str(flag), error, "200=", tag, "1:200"])


def write_fastq(path, reads):
    text = "".join(f"@r{i} 1:N:0\n{read}\n+\n{'F' * len(read)}\n" for i, read in enumerate(reads))
    path.write_bytes(gzip.compress(text.encode(), mtime=0) if path.suffix == ".gz" else text.encode())


def write_sheet(path, samples=SAMPLES):
    path.write_text("".join(f"{r}\t{c}\t{'DNA' if c == 'DNA' else 'RNA'}\n" for r, c in samples))


def invoke(command, **options):
    """invoke("count-barcodes", barcode_length=20) runs `mprasuite count-barcodes --barcode-length 20`."""
    words = [command]
    for name, value in options.items():
        words += ["--" + name.replace("_", "-")] + ([] if value is True else [str(value)])
    return CliRunner().invoke(main, words)


def run(command, **options):
    result = invoke(command, **options)
    assert result.exit_code == 0, result.output
    return result


def failure(command, **options):
    """The message of a command that must fail cleanly."""
    result = invoke(command, **options)
    assert result.exit_code == 1 and isinstance(result.exception, SystemExit), result.output
    return result.stderr


def compile_options(directory, **options):
    files = {"dictionary": directory / "dictionary.parsed", "samples": directory / "samples.tsv"}
    return files | {"barcodes_dir": directory, "id": "L", "outdir": directory / "out", "threads": 2} | options


def count_library(directory, dictionary, reads, count_options=None, **options):
    """Run both steps on {replicate: reads}; returns the output directory."""
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "dictionary.parsed").write_text("".join(f"{line}\n" for line in dictionary))
    write_sheet(directory / "samples.tsv")
    threads = options.get("threads", 2)
    for replicate, sequences in reads.items():
        fastq = directory / f"{replicate}.fastq.gz"
        write_fastq(fastq, sequences)
        shared = {"fastq": fastq, "sample": replicate, "outdir": directory, "threads": threads}
        run("count-barcodes", **shared, **(count_options or {}))
    run("count-compile", **compile_options(directory, **options))
    return directory / "out"


def read_table(path):
    data = path.read_bytes()
    lines = (gzip.decompress(data) if path.suffix == ".gz" else data).decode().splitlines()
    return [line.split("\t") for line in lines]


def expected_tables(dictionary, reads, length, orientation, offset, max_error):
    """The barcode table, the per-cell tables, both oligo tables, the barcodes and reads per flag, and how
    many barcodes could have been counted."""
    rows = {}
    for line in dictionary:  # a later row of a barcode replaces an earlier one
        barcode, oligo, _, _, flag, _, *alignment = line.split("\t")
        rows[barcode] = (oligo, flag, alignment)

    def barcode_of(read):
        window = read[offset : offset + length]
        return window if orientation == 2 else reverse_complement(window)

    seen = {name: Counter(map(barcode_of, sequences)) for name, sequences in reads.items()}
    names = [name for name, _ in SAMPLES]
    cells = {cell: [n for n, c in SAMPLES if c == cell] for cell in ("DNA", "K562", "HepG2")}

    joint, per_cell, oligo_reads, oligo_barcodes = [], {"K562": [], "HepG2": []}, {}, {}
    countable = 0
    for barcode, (oligo, flag, alignment) in sorted(rows.items()):
        counts = {name: seen[name][barcode] for name in names}
        if flag not in "02" or oligo == "*" or float(alignment[0]) > max_error:
            continue
        countable += 1
        if not any(counts.values()):
            continue
        joint.append([barcode, oligo, *alignment, *(str(counts[n]) for n in names)])
        for cell, table in per_cell.items():
            shown = [counts[n] for n in cells["DNA"] + cells[cell]]
            if any(shown):
                table.append([barcode, oligo, *map(str, shown)])
        oligo_reads.setdefault(oligo, Counter()).update(counts)
        observed = Counter({n: 1 for n in names if counts[n]})
        observed.update(
            {f"any:{cell}": 1 for cell, members in cells.items() if any(counts[n] for n in members)}
        )
        oligo_barcodes.setdefault(oligo, Counter()).update(observed)

    def oligo_table(totals, columns):
        return [[oligo, *(str(totals[oligo][c]) for c in columns)] for oligo in sorted(totals)]

    flags = {name: {} for name in names}
    for name in names:
        for barcode, count in seen[name].items():
            tally = flags[name].setdefault(
                rows[barcode][1] if barcode in rows else "-", {"barcodes": 0, "reads": 0}
            )
            tally["barcodes"] += 1
            tally["reads"] += count
    any_columns = [f"any:{cell}" for cell in cells]
    return (
        joint,
        per_cell,
        oligo_table(oligo_reads, names),
        oligo_table(oligo_barcodes, names + any_columns),
        flags,
        countable,
    )


def assert_tables(out, expected, gz=".gz"):
    joint, per_cell, oligo_reads, oligo_barcodes, flags, countable = expected
    names = [name for name, _ in SAMPLES]
    header, *rows = read_table(out / f"L.count{gz}")
    assert header[:4] + header[5:] == ["Barcode", "Oligo", "Error", "CIGAR", "Aln_Start:Stop", *names]
    assert rows == joint
    for cell, table in per_cell.items():
        columns = [n for n, c in SAMPLES if c == "DNA"] + [n for n, c in SAMPLES if c == cell]
        assert read_table(out / f"L_{cell}.counts{gz}") == [["Barcode", "Oligo", *columns], *table]
    assert read_table(out / "L.oligo_counts.tsv.gz") == [["Oligo", *names], *oligo_reads]
    any_columns = ["any:DNA", "any:K562", "any:HepG2"]
    assert read_table(out / "L.oligo_barcodes.tsv.gz") == [["Oligo", *names, *any_columns], *oligo_barcodes]
    summary = json.loads((out / "L.count.json").read_text())
    assert {s["replicate"]: s["flags"] for s in summary["samples"]} == flags
    assert summary["counted_barcodes"] == len(joint) and summary["oligos"] == len(oligo_reads)
    assert summary["countable_barcodes"] == countable


# --- the engine against the plain Python rules ----------------------------------------------------


@st.composite
def libraries(draw):
    length = draw(st.sampled_from([4, 20, 21, 22, 42]))  # 21 | 22 is where keys change from 64 to 128 bits
    offset = draw(st.integers(0, 3))
    orientation = draw(st.sampled_from([1, 2]))
    pool = draw(
        st.lists(st.text("ACGTN", min_size=length, max_size=length), min_size=3, max_size=12, unique=True)
    )
    row = st.builds(
        dictionary_line,
        st.sampled_from(pool),
        st.sampled_from(["o1", "o2", "o10", "*"]),
        st.integers(0, 3),
        st.sampled_from(["0.000", "0.049", "0.050", "0.051", "1.000"]),
    )
    dictionary = draw(st.lists(row, min_size=1, max_size=15))
    # one barcode that is certainly known, because a library without any match is an error
    dictionary.append(dictionary_line(pool[0], "o1"))
    template = st.sampled_from([b if orientation == 2 else reverse_complement(b) for b in pool])
    read = st.builds(lambda b, end: ("ACG"[:offset] + b + "TCTAGA")[:end], template, st.integers(0, 60))
    reads = {name: draw(st.lists(read, min_size=1, max_size=25)) for name, _ in SAMPLES}
    first = pool[0] if orientation == 2 else reverse_complement(pool[0])
    reads["plasmid_r1"].append("ACG"[:offset] + first)
    max_error = draw(st.sampled_from([0.0, 0.05, 0.1]))
    return dictionary, reads, length, orientation, offset, max_error


@settings(max_examples=60, deadline=None, suppress_health_check=[HealthCheck.function_scoped_fixture])
@given(library=libraries())
def test_random_libraries(library, tmp_path_factory):
    dictionary, reads, length, orientation, offset, max_error = library
    options = {"barcode_length": length, "barcode_orientation": orientation, "barcode_offset": offset}
    out = count_library(tmp_path_factory.mktemp("library"), dictionary, reads, options, max_error=max_error)
    assert_tables(out, expected_tables(*library))


@pytest.fixture(scope="module")
def large_library():
    """100,000 dictionary rows in random order, enough for several of the blocks it is read in."""
    rng = random.Random(3)
    barcodes = ["".join(rng.choices("ACGT", k=20)) for _ in range(95_000)]
    dictionary = [
        dictionary_line(
            b,
            f"oligo{rng.randrange(3000)}",
            rng.choice([0, 0, 0, 1, 2]),
            rng.choice(["0.000", "0.050", "0.200"]),
            ":200",
        )
        for b in barcodes + rng.sample(barcodes, 5_000)
    ]
    reads = {
        name: [
            rng.choice(barcodes) if rng.random() < 0.9 else "".join(rng.choices("ACGT", k=20))
            for _ in range(40_000)
        ]
        for name, _ in SAMPLES
    }
    return dictionary, reads


def test_large_unsorted_dictionary_and_thread_counts(large_library, tmp_path):
    dictionary, reads = large_library
    one = count_library(tmp_path / "one", dictionary, reads, threads=1)
    assert_tables(one, expected_tables(dictionary, reads, 20, 2, 0, 0.05))
    assert read_table(one / "L.count.gz")[0][4] == "cs"
    summary = json.loads((one / "L.count.json").read_text())
    assert (summary["dictionary_rows"], summary["duplicate_rows"]) == (100_000, 5_000)
    three = count_library(tmp_path / "three", dictionary, reads, threads=3)
    for a, b in [(one, three), (one.parent, three.parent)]:
        for file in a.glob("*.gz"):
            assert file.read_bytes() == (b / file.name).read_bytes(), file.name


def test_files_of_a_replicate_are_added_up(tmp_path):
    write_fastq(tmp_path / "a.fastq", ["ACGTACGT", "ACGTTTTT"])
    write_fastq(tmp_path / "b.fastq.gz", ["ACGTACGT", "AC"])
    files = f"{tmp_path}/a.fastq,{tmp_path}/b.fastq.gz"
    run("count-barcodes", fastq=files, sample="r1", outdir=tmp_path, barcode_length=4, preset="ENCSR753ZRI")
    assert read_table(tmp_path / "r1.barcodes.tsv.gz") == [["AC", "1"], ["ACGT", "3"]]
    summary = json.loads((tmp_path / "r1.barcodes.json").read_text())
    assert (summary["reads"], summary["short_reads"], summary["distinct_barcodes"]) == (4, 1, 2)
    assert summary["options"] == {"barcode_orientation": 2, "barcode_length": 4, "barcode_offset": 0}
    assert summary["preset"] == "encode-2022-09"  # not the accession that was given


# --- presets and layouts --------------------------------------------------------------------------

LIBRARY = [
    dictionary_line("ACGTACGTACGTACGTACGT", "o1"),
    dictionary_line("TTTTTTTTTTTTTTTTTTTT", "o2", 2, "0.300"),
]
READS = {name: ["ACGTACGTACGTACGTACGT", "TTTTTTTTTTTTTTTTTTTT"] for name, _ in SAMPLES}


def test_legacy_presets_write_plain_files_and_old_statistics(tmp_path):
    out = count_library(tmp_path, LIBRARY, READS, preset="ENCSR274WZF", write_tags=True, reproduce_errors=True)
    names = {f.name for f in out.iterdir()}
    assert {"L.count", "L_K562.counts", "L_HepG2.counts", "K562_r1.tag", "L.oligo_counts.tsv.gz"} <= names
    assert not {"L.count.gz", "L_DNA.counts"} & names
    assert read_table(out / "L.stats")[0][:3] == ["plasmid_r1", "", "1"]  # an error: the project was left out
    corrected = count_library(tmp_path / "corrected", LIBRARY, READS, preset="ENCSR274WZF", write_tags=True)
    assert read_table(corrected / "L.stats")[0][:3] == ["plasmid_r1", "L", "1"]
    for name in names - {"L.stats", "L.count.json"}:
        assert (corrected / name).read_bytes() == (out / name).read_bytes(), name
    assert json.loads((out / "L.count.json").read_text())["preset"] == "encode-2022-12"
    assert (out / "L_condition.txt").read_text() == "".join(f"{r}\t{c}\n" for r, c in SAMPLES)


def test_tag_files_list_every_barcode_with_its_status(tmp_path):
    """The golden data have no flag above 2, for which associate_tags.pl also had a status."""
    barcodes = ["A" * 20, "C" * 20, "G" * 20, "T" * 20]
    dictionary = [dictionary_line(b, "o1", flag, "0.010", ":200") for flag, b in enumerate(barcodes)]
    reads = {name: [*barcodes, barcodes[0], "ACGT"] for name, _ in SAMPLES}
    out = count_library(tmp_path, dictionary, reads, write_tags=True, no_gzip=True)
    alignment = ["0.010", "200=", ":200", "1:200"]
    assert read_table(out / "K562_r1.tag") == [
        ["A" * 20, "2", "0", "o1", "0", "A" * 20, *alignment],
        ["ACGT", "1", "-9", "-", "-", "ACGT", "NA", "NA", "NA", "NA"],
        ["C" * 20, "1", "-4", "o1", "1", "C" * 20, *alignment],
        ["G" * 20, "1", "-5", "o1", "2", "G" * 20, *alignment],
        ["T" * 20, "1", "-6", "o1", "3", "T" * 20, *alignment],
    ]


def test_options_override_the_preset(tmp_path):
    out = count_library(tmp_path, LIBRARY, READS, no_gzip=True, max_error=0.3)
    assert [row[1] for row in read_table(out / "L.count")] == ["Oligo", "o1", "o2"]
    header, first = read_table(out / "L.stats")[:2]
    assert header == list(STATS_COLUMNS) and first == [
        "plasmid_r1",
        "L",
        "1",
        "1",
        "2",
        "50.00",
        "2",
        "2",
        "50.00",
    ]
    assert json.loads((out / "L.count.json").read_text())["options"] == {
        "max_error": 0.3,
        "legacy_stats": False,
        "reproduce_errors": False,
        "gzip": False,
    }


def test_cell_tables_list_the_barcodes_of_their_replicates_unless_legacy(tmp_path):
    common, in_k562 = (line.split("\t")[0] for line in LIBRARY)
    reads = {"plasmid_r1": [common], "K562_r1": [in_k562], "K562_r2": [common], "HepG2_r1": [common]}
    out = count_library(tmp_path, LIBRARY, reads, max_error=0.3, no_gzip=True)
    assert [row[0] for row in read_table(out / "L_K562.counts")] == ["Barcode", common, in_k562]
    assert [row[0] for row in read_table(out / "L_HepG2.counts")] == ["Barcode", common]
    run("count-compile", **compile_options(tmp_path, max_error=0.3, preset="mprasuite-1.0"))
    assert read_table(out / "L_HepG2.counts")[-1] == [in_k562, "o2", "0", "0"]


def test_plasmid_columns_come_first_unless_legacy(tmp_path):
    count_library(tmp_path, LIBRARY, READS)
    write_sheet(tmp_path / "samples.tsv", SAMPLES[::-1])
    out = tmp_path / "out"
    run("count-compile", **compile_options(tmp_path))
    assert read_table(out / "L_K562.counts.gz")[0][2:] == ["plasmid_r1", "K562_r2", "K562_r1"]
    assert read_table(out / "L.count.gz")[0][6:] == ["HepG2_r1", "K562_r2", "K562_r1", "plasmid_r1"]
    run("count-compile", **compile_options(tmp_path, preset="mprasuite-1.0"))
    assert read_table(out / "L_K562.counts")[0][2:] == ["K562_r2", "K562_r1", "plasmid_r1"]


def replicate_summary(name, **flags):
    flags = {
        {"missing": "-"}.get(k, k.strip("f")): dict(zip(("barcodes", "reads"), v)) for k, v in flags.items()
    }
    return {"name": name, "flags": flags, "counted": flags.get("0", {"barcodes": 0, "reads": 0})}


def test_statistics():
    full = replicate_summary("a", missing=(4, 10), f0=(20, 70), f1=(2, 11), f2=(1, 9))
    partial = replicate_summary("b", f0=(20, 90), f1=(2, 10))
    assert stats_text([full], "P") == (
        "\t".join(STATS_COLUMNS) + "\na\tP\t20\t70\t90\t77.78\t27\t100\t70.00\n",
        [],
    )
    legacy, warnings = stats_text([full], "P", legacy=True, errors=True)
    assert legacy == "a\t\t20\t70\t93\t75.27\t27\t100\t70.00\n" and "3 too high" in warnings[0]
    assert stats_text([full], "P", legacy=True) == ("a\tP\t20\t70\t90\t77.78\t27\t100\t70.00\n", [])  # without the errors
    # with a flag missing anywhere, awk went wrong for every replicate; then no legacy arithmetic is kept
    both, warnings = stats_text([full, partial], "P", legacy=True, errors=True)
    assert both.splitlines()[0].split("\t")[4] == "90" and warnings[0].startswith("b: not all of the flags")
    # awk also went wrong if nothing was counted, because the last of its seven lines was missing
    uncounted = full | {"counted": {"barcodes": 0, "reads": 0}}
    assert stats_text([uncounted], "P", legacy=True, errors=True)[0] == "a\t\t20\t70\t90\t77.78\t27\t100\t70.00\n"
    assert (
        log_text([partial]) == "Stats for b\nFlag\tBC Count\tRead Sum\n0\t20\t90\n1\t2\t10\ncounted\t20\t90\n"
    )


# --- damaged and inconsistent input ---------------------------------------------------------------


@pytest.mark.parametrize(
    "line, message",
    [
        ("ACGT\to1\t1", "expected 10 tab-separated columns, found 3"),
        (dictionary_line("ACGT") + "\t", "expected 10 tab-separated columns, found 11"),
        (dictionary_line("ACGU"), "'ACGU' is not a barcode"),
        (dictionary_line(""), "the barcode is empty"),
        (dictionary_line("ACGT", flag="PASS"), "the flag (column 5) is 'PASS'"),
        (dictionary_line("ACGT", error="0.1,0.2"), "the error rate (column 7) is '0.1,0.2'"),
        (dictionary_line("A" * 43), "has 43 bases; the dictionary starts with shorter ones"),
    ],
)
def test_malformed_dictionary_rows_are_located(tmp_path, line, message):
    count_library(tmp_path, LIBRARY, READS)
    filler = [
        dictionary_line("ACGTACGTACGTACGTACGT", "o" * 100)
    ] * 50_000  # puts the row beyond the first block
    (tmp_path / "dictionary.parsed").write_text("\n".join([*filler, line, *LIBRARY]) + "\n")
    stderr = failure("count-compile", **compile_options(tmp_path))
    assert "dictionary.parsed, line 50001: " in stderr and message in stderr


def test_truncated_dictionary_is_an_error(tmp_path):
    """The Perl scripts went on with the rows they had got from gunzip."""
    count_library(tmp_path, LIBRARY, READS)
    packed = gzip.compress("".join(f"{line}\n" for line in LIBRARY * 5000).encode())
    options = compile_options(tmp_path, dictionary=tmp_path / "dictionary.parsed.gz")
    options["dictionary"].write_bytes(packed)
    run("count-compile", **options)
    options["dictionary"].write_bytes(packed[:-20])
    assert "dictionary.parsed.gz: " in failure("count-compile", **options)


def test_line_ends_and_row_order_of_the_dictionary_do_not_matter(tmp_path):
    out = count_library(tmp_path, LIBRARY, READS)
    expected = read_table(out / "L.count.gz")
    for text in ("\n".join(LIBRARY[::-1]), "\r\n".join([*LIBRARY, ""])):
        (tmp_path / "dictionary.parsed").write_bytes(text.encode())
        run("count-compile", **compile_options(tmp_path))
        assert read_table(out / "L.count.gz") == expected


def test_good_barcodes_above_the_error_limit_are_reported(tmp_path):
    count_library(tmp_path, [*LIBRARY, dictionary_line("GGGGGGGGGGGGGGGGGGGG", error="0.060")], READS)
    stderr = run("count-compile", **compile_options(tmp_path)).stderr
    assert "1 barcodes flagged as good have an error rate over 0.05 and are not counted" in stderr


def test_wrong_orientation_is_an_error(tmp_path):
    """Even though a few barcodes still match, as they do in every real library."""
    barcode = "ACCTGTTGCATTAGACCGTA"
    dictionary = [dictionary_line(barcode), dictionary_line("T" * 20)]
    count_library(tmp_path, dictionary, {name: [barcode] * 1999 + ["A" * 20] for name, _ in SAMPLES})
    for name, _ in SAMPLES:
        fastq = tmp_path / f"{name}.fastq.gz"
        run("count-barcodes", fastq=fastq, sample=name, outdir=tmp_path, barcode_orientation=1)
    assert "check the --barcode-orientation" in failure("count-compile", **compile_options(tmp_path))


def test_replicates_with_few_counted_reads_are_reported(tmp_path):
    good, unknown = "ACGTACGTACGTACGTACGT", "GGGGGGGGGGGGGGGGGGGG"
    reads = {
        "plasmid_r1": [good],
        "K562_r1": [unknown] * 3,
        "K562_r2": [good, unknown],
        "HepG2_r1": [good] + [unknown] * 3,
    }
    out = count_library(tmp_path, LIBRARY, reads)
    message = "less than half of the reads are counted: K562_r1 0.0%, HepG2_r1 25.0%"
    assert f"Warning: {message}\n" in run("count-compile", **compile_options(tmp_path)).stderr
    assert json.loads((out / "L.count.json").read_text())["warnings"] == [message]


def test_barcodes_that_the_rna_contradicts(tmp_path):
    """31 oligos with 30 barcodes of 8 plasmid reads each. The first 11 are very active in K562, with 32 RNA reads per barcode, the others give one.
    One barcode of each very active oligo has no RNA. HepG2 has too little RNA to call anything active."""
    codes = ["".join(c) for c in itertools.islice(itertools.product("ACGT", repeat=6), 31 * 30 + 1)]
    dictionary = [dictionary_line(code, f"o{i // 30}") for i, code in enumerate(codes[:-1])]
    reads = {"plasmid_r1": [code for code in codes[:-1] for _ in range(8)] + [codes[-1]], "HepG2_r1": codes[:3]}
    rna = [32 if i // 30 < 11 and i % 30 else int(i // 30 >= 11) for i in range(31 * 30)]
    for k, name in enumerate(("K562_r1", "K562_r2")):  # added up over the replicates
        reads[name] = [code for code, n in zip(codes, rna) for _ in range(n // 2 if k else n - n // 2)]
    out = count_library(tmp_path, dictionary, reads, {"barcode_length": 6})
    found = json.loads((out / "L.count.json").read_text())["contradicted"]
    # an eighth of (32 + 1) / (8 + 1): all barcodes with one read or none are below it
    assert found["K562"] == {"very_active_oligos": 11, "barcodes": 330, "with_little_rna": 11, "random_with_little_rna": pytest.approx(611 / 930), "usual_rna_reads": 32.0}
    assert found["HepG2"]["very_active_oligos"] == 0 and list(found) == ["HepG2", "K562"]


def test_damaged_barcode_tables(tmp_path):
    count_library(tmp_path, LIBRARY, READS)
    table = tmp_path / "K562_r2.barcodes.tsv.gz"
    good = table.read_bytes()
    for content, message in [
        (b"TTTT\t1\nACGT\t1\n", "line 2: barcodes are not in ascending order"),
        (b"ACGT\t1\nACGT\t1\n", "line 2: barcodes are not in ascending order"),
        (b"ACGT\t0\n", "line 1: the count is not a positive integer"),
        (b"ACGT\n", "line 1: expected barcode and count"),
        (b"", "K562_r2.barcodes.tsv.gz is empty"),
        (good[:-9], "K562_r2.barcodes.tsv.gz, line "),
    ]:
        table.write_bytes(content)
        assert message in failure("count-compile", **compile_options(tmp_path)), content
    for replicate in ("K562_r1", "K562_r2"):
        (tmp_path / f"{replicate}.barcodes.tsv.gz").unlink()
    message = failure("count-compile", **compile_options(tmp_path))
    assert "samples.tsv" in message and "K562_r1.barcodes" in message and "K562_r2.barcodes" in message


def test_reads_that_cannot_be_counted(tmp_path):
    write_fastq(tmp_path / "empty.fastq.gz", [])
    write_fastq(tmp_path / "good.fastq.gz", ["ACGT" * 6] * 2000)
    (tmp_path / "cut.fastq.gz").write_bytes((tmp_path / "good.fastq.gz").read_bytes()[:-20])

    def message(fastq, **options):
        files = ",".join(str(tmp_path / name) for name in fastq.split(","))
        return failure("count-barcodes", fastq=files, sample="r1", outdir=tmp_path, **options)

    assert "no reads in" in message("empty.fastq.gz")
    assert "cut.fastq.gz" in message("cut.fastq.gz")
    assert "missing.fastq.gz" in message("missing.fastq.gz")
    assert "barcode length is 1 to 42" in message("good.fastq.gz", barcode_length=43)
    assert "unknown preset" in message("good.fastq.gz", preset="v3")
    assert "good.fastq.gz more than once" in message("good.fastq.gz,empty.fastq.gz,good.fastq.gz")
    assert not (tmp_path / "r1.barcodes.tsv.gz").exists() and not (tmp_path / "r1.barcodes.json").exists()


# --- quality control ------------------------------------------------------------------------------


def test_qc_numbers_and_figure(tmp_path):
    """Oligo a has 12 barcodes and b has 2; HepG2 has no read that counts. Covered well means more than 10
    barcodes or 20 reads: K562_r2 has exactly 10 barcodes of a, the plasmid exactly 20 reads of b."""
    a, b = '"a', "b"  # an unpaired quote would swallow rows if the tables were read as CSV
    barcodes = ["".join(p) for p in itertools.islice(itertools.product("ACGT", repeat=20), 15)]
    dictionary = [dictionary_line(barcode, a) for barcode in barcodes[:12]]
    dictionary += [dictionary_line(barcode, b) for barcode in barcodes[12:14]]
    dictionary.append(dictionary_line(barcodes[14], f"{a},{b}", 1, "0.000,0.000"))
    reads = {
        "plasmid_r1": barcodes[:12] * 2 + barcodes[12:14] * 10,  # a: 24 reads, b: 20
        "K562_r1": barcodes[:11] * 3 + [barcodes[12]],  # a: 33 reads from 11 barcodes, b: 1
        "K562_r2": barcodes[2:12] + ["T" * 20] * 11,  # a: 10 reads from 10 barcodes, b: none
        "HepG2_r1": [barcodes[14]] * 3 + ["T" * 20],
    }
    out = count_library(tmp_path, dictionary, reads)
    run("qc-count", count_dir=out, id="L", outdir=tmp_path / "qc")
    report = json.loads((tmp_path / "qc/L.count_qc.json").read_text())

    replicates = {row["replicate"]: row for row in report["replicates"]}
    celltypes = {row["celltype"]: row for row in report["celltypes"]}
    assert list(replicates) == [name for name, _ in SAMPLES] and list(celltypes) == ["DNA", "K562", "HepG2"]
    above = {
        name: tuple(row[m]["oligos_above_threshold"] for m in ("barcodes_per_oligo", "reads_per_oligo"))
        for name, row in (replicates | celltypes).items()
    }
    # K562 as a whole: a has 12 barcodes and (33 + 10) / 2 = 21.5 reads
    assert above == {
        "plasmid_r1": (1, 1),
        "K562_r1": (1, 1),
        "K562_r2": (0, 0),
        "HepG2_r1": (0, 0),
        "DNA": (1, 1),
        "K562": (1, 1),
        "HepG2": (0, 0),
    }
    assert replicates["plasmid_r1"]["reads_per_oligo"] == {
        "median": 22.0,
        "mean": 22.0,
        "oligos_above_threshold": 1,
        "fraction_above_threshold": 0.5,
    }
    assert celltypes["K562"]["barcodes_per_oligo"]["mean"] == 6.5  # (12 + 1) / 2 barcodes in either replicate
    assert celltypes["K562"]["reads_per_oligo"]["mean"] == 11.0  # (21.5 + 0.5) / 2
    assert replicates["HepG2_r1"]["read_fractions"] == {
        "one oligo": 0.0,
        "several oligos": 0.75,
        "failed alignment": 0.0,
        "not in dictionary": 0.25,
    }
    assert celltypes["K562"]["read_fractions"]["not in dictionary"] == 0.2  # 11 of 34 + 21 reads
    matrix = report["correlation"]["matrix"]
    assert matrix[0][1] == matrix[1][0] == 1.0 and matrix[3] == [None] * 4  # two oligos; no reads at all
    assert (tmp_path / "qc/L.count_qc.png").read_bytes().startswith(b"\x89PNG")
    assert (tmp_path / "qc/L.count_qc.pdf").read_bytes().startswith(b"%PDF")


def test_replicates_are_correlated_on_a_log_scale():
    # both add up to a million reads
    reads = pd.DataFrame({"r1": [0, 30, 7, 999_963], "r2": [1, 60, 3, 999_936]})
    expected = np.corrcoef(np.log2(reads["r1"] + 1), np.log2(reads["r2"] + 1))[0, 1]
    assert replicate_correlation(reads).loc["r1", "r2"] == pytest.approx(expected)
    assert replicate_correlation(reads * [1, 10]).loc["r1", "r2"] == pytest.approx(expected)


def test_qc_needs_the_output_of_count_compile(tmp_path):
    assert "L.count.json" in failure("qc-count", count_dir=tmp_path, id="L", outdir=tmp_path)


# --- sample sheets --------------------------------------------------------------------------------


def sheet(tmp_path, text):
    (tmp_path / "samples.tsv").write_text(text)
    return tmp_path / "samples.tsv"


def test_sample_sheet_layouts(tmp_path):
    expected = [Sample("P-1", "DNA", "DNA"), Sample("293T_r1", "293T", "RNA")]
    rows = "P-1\tDNA\tDNA\n293T_r1\t293T\tRNA\n"
    for text in (
        rows,
        "Replicate\tCellType\tMaterial\n" + rows,
        "\ufeff" + rows.replace("\n", "\r\n") + "\n",
    ):
        assert read_samples(sheet(tmp_path, text)) == expected
    acc_id = "b.gz\tP-1\tDNA\tDNA\nc.gz\t293T_r1\t293T\tRNA\na.gz\tP-1\tDNA\tDNA\n"
    assert read_samples(sheet(tmp_path, acc_id)) == [
        Sample("P-1", "DNA", "DNA", ("b.gz", "a.gz")),
        Sample("293T_r1", "293T", "RNA", ("c.gz",)),
    ]


@pytest.mark.parametrize(
    "text, message",
    [
        ("", "no samples"),
        ("replicate\tcelltype\tmaterial\n", "no samples"),
        ("P DNA DNA\n", "line 1: found 1 tab-separated columns"),
        ("P\tDNA\tDNA\nx\ta.gz\tK_r1\tK562\tRNA\n", "line 2: found 5 tab-separated columns"),
        ("P\tDNA\tDNA\na.gz\tK_r1\tK562\tRNA\n", "line 2: found 4 tab-separated columns"),
        ("P\tDNA\tDNA\nK_r1\tK562\tRNA\nK_r1\tK562\tRNA\n", "line 3: replicate K_r1 is listed twice"),
        ("P\tDNA\tDNA\nK_r1\tK562\tcDNA\n", "line 2: material 'cDNA' of K_r1 is neither DNA nor RNA"),
        ("P\tplasmid\tDNA\n", "line 1: P has cell type plasmid and material DNA"),
        ("P\tDNA\tDNA\nK_r1\tDNA\tRNA\n", "line 2: K_r1 has cell type DNA and material RNA"),
        ("K_r1\tK562\tRNA\n", "no DNA (plasmid) replicate"),
        ("P\tDNA\tDNA\nK r1\tK562\tRNA\n", "line 2: replicate 'K r1'"),
        ("P\tDNA\tDNA\nK_r1\tK562/dex\tRNA\n", "line 2: cell type 'K562/dex'"),
        ("P\tDNA\tDNA\nOligo\tK562\tRNA\n", "line 2: 'Oligo' cannot be a replicate name"),
        (
            "a\tP\tDNA\tDNA\nb\tK_r1\tK562\tRNA\nc\tK_r1\tHepG2\tRNA\n",
            "line 3: K_r1 is HepG2 RNA here but K562 RNA above",
        ),
        ("a\tP\tDNA\tDNA\nb\tK_r1\tK562\tRNA\nb\tK_r2\tK562\tRNA\n", "line 3: b is listed twice"),
    ],
)
def test_sample_sheet_errors(tmp_path, text, message):
    with pytest.raises(ValueError) as error:
        read_samples(sheet(tmp_path, text))
    assert message in str(error.value) and "samples.tsv" in str(error.value)
