"""Read accounting: the .log and .stats files.

Both are made from the replicate summaries of `_native.compile_counts`: a dict per replicate with
`name`, `flags` (dictionary flag to barcodes and reads; "-" is a barcode that is not in the
dictionary) and `counted` (barcodes and reads that entered the count table).
"""

from __future__ import annotations

NOT_IN_DICTIONARY, GOOD, SEVERAL_OLIGOS, FAILED_ALIGNMENT = "-", "0", "1", "2"

STATS_COLUMNS = (
    "replicate",
    "project",
    "good_barcodes",  # one oligo, aligned within the error limit
    "good_reads",
    "matched_reads",  # barcode is in the dictionary
    "good_percent_of_matched",
    "all_barcodes",
    "all_reads",
    "good_percent_of_all",
)


def log_text(replicates: list[dict]) -> str:
    """What compile_bc.pl printed. A flag that no barcode has gets no row."""
    lines = []
    for replicate in replicates:
        rows = sorted(replicate["flags"].items())
        if replicate["counted"]["barcodes"]:
            rows.append(("counted", replicate["counted"]))
        lines += [f"Stats for {replicate['name']}", "Flag\tBC Count\tRead Sum"]
        lines += [f"{flag}\t{tally['barcodes']}\t{tally['reads']}" for flag, tally in rows]
    return "".join(f"{line}\n" for line in lines)


def stats_text(
    replicates: list[dict], project: str, legacy: bool = False, errors: bool = False
) -> tuple[str, list[str]]:
    """The .stats table, without a header if `legacy`, and warnings about how the old version of it deviates.

    The old pipeline made this table by running awk over blocks of seven lines of the .log file. That
    works only if every replicate has all of the flags "-", 0, 1 and 2 and no others. Even then it
    added the number 3 to matched_reads instead of the third field. `errors` keeps this, along with
    the empty project column, but only where awk would have worked.
    """
    complete = {NOT_IN_DICTIONARY, GOOD, SEVERAL_OLIGOS, FAILED_ALIGNMENT}
    odd = [r["name"] for r in replicates if set(r["flags"]) != complete or not r["counted"]["barcodes"]]
    extra = 3 if errors and not odd else 0
    warnings = []
    if errors and odd:
        warnings.append(
            f"{', '.join(odd)}: not all of the flags -, 0, 1 and 2 occur, or others do. The old pipeline "
            "would have written wrong numbers to the .stats file; the ones written now are correct."
        )
    elif errors:
        warnings.append(
            "matched reads in the .stats file are 3 too high in every row, as in the old pipeline"
        )

    lines = [] if legacy else ["\t".join(STATS_COLUMNS)]
    for replicate in replicates:
        flags = replicate["flags"]
        good = flags.get(GOOD, {"barcodes": 0, "reads": 0})
        barcodes = sum(tally["barcodes"] for tally in flags.values())
        reads = sum(tally["reads"] for tally in flags.values())
        missing = flags.get(NOT_IN_DICTIONARY, {"reads": 0})["reads"]
        matched = reads - missing + extra
        row = [replicate["name"], "" if errors else project, good["barcodes"], good["reads"], matched]
        row += [_percent(good["reads"], matched), barcodes, reads, _percent(good["reads"], reads)]
        lines.append("\t".join(map(str, row)))
    return "".join(f"{line}\n" for line in lines), warnings


def _percent(part: int, whole: int) -> str:
    return f"{part / whole * 100:.2f}" if whole else "NA"
