#!/usr/bin/env python3
"""Accept a change of the v2 results: run the v2 preset again and replace tests/golden/pipeline/v2.

    update_v2.py --reason "reject reads with N in the barcode (#42)"
    update_v2.py --dry-run                                      only show what has changed

The differences are printed and recorded with the reason in v2/CHANGES.md, so that a reviewer sees both.
The results of the original code next to it are never touched: legacy presets must keep reproducing them.
"""

import argparse
import shutil
import subprocess
import sys
import tempfile
from datetime import date
from pathlib import Path

from harness import (
    DICTIONARY,
    GOLDEN,
    LIBRARY_ID,
    ROOT,
    compare_directories,
    find_output,
    open_binary,
    run_count,
    run_match,
    run_model,
    write_gz,
)

PARTS = ("match/plain", "match/satmut", "count", "model/plain", "model/satmut")
V2 = GOLDEN / "v2"


def run_part(part: str, outdir: Path):
    """Run one step with the v2 preset. Each step starts from committed inputs, so failures do not spread."""
    step, _, library = part.partition("/")
    source = GOLDEN / part / "input"
    if step == "match":
        run_match("v2", source, outdir, satmut=library == "satmut")
    elif step == "count":
        plain = GOLDEN / "match" / "plain"
        run_count("v2", plain / "dev" / f"{DICTIONARY.format(LIBRARY_ID)}.gz", plain / "input", outdir)
    else:
        # most oligos of `satmut` are mutants of an active one, so "most oligos are inactive" does not hold there
        method = "ssn" if library == "satmut" else "ss"
        run_model("v2", source / f"{LIBRARY_ID}.count.gz", source / f"{LIBRARY_ID}_attributes.tsv",
                  source / f"{LIBRARY_ID}_condition.txt", outdir, options=["--method", method])


def kept_files(part: str, outdir: Path) -> list[Path]:
    """The outputs worth reviewing; JSON summaries and logs may change freely."""
    if part.startswith("match"):
        return [find_output(outdir, f"{DICTIONARY.format(LIBRARY_ID)[:-len('.parsed')]}.{end}") for end in ("parsed", "plothist", "hist")]
    if part == "count":
        return [find_output(outdir, name) for name in (f"{LIBRARY_ID}.count", f"{LIBRARY_ID}_K562.counts", f"{LIBRARY_ID}.oligo_counts.tsv",
                                                          f"{LIBRARY_ID}.stats")]
    return sorted(p for p in (outdir / "results").iterdir() if "_counts" not in p.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--reason", help="why the results change; goes to CHANGES.md")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--only", action="append", choices=PARTS)
    a = parser.parse_args()
    if not a.dry_run and not (a.reason or "").strip():
        parser.error("give --reason, or --dry-run to see what has changed")
    notes = []
    with tempfile.TemporaryDirectory(prefix="mprasuite_v2_") as scratch:
        for part in a.only or PARTS:
            outdir, new = Path(scratch) / "run" / part, Path(scratch) / "new" / part
            run_part(part, outdir)
            for path in kept_files(part, outdir):
                with open_binary(path) as file:
                    data = file.read()
                target = new / path.relative_to(outdir)
                write_gz(target if target.suffix == ".gz" else target.with_name(target.name + ".gz"), data)
            if not (V2 / part).is_dir():
                notes.append(f"{part}: new")
            else:
                failed = compare_directories(V2 / part, new)
                notes += [f"{part}/{name}: {'; '.join(differences)}" for name, differences in failed.items()]
                notes += [f"{part}/{p.relative_to(new)}: new" for p in sorted(new.rglob("*"))
                          if p.is_file() and not (V2 / part / p.relative_to(new)).exists()]
        print("\n".join(notes) or "nothing has changed")
        if a.dry_run or not notes:
            return 0
        for part in a.only or PARTS:
            shutil.rmtree(V2 / part, ignore_errors=True)
            shutil.copytree(Path(scratch) / "new" / part, V2 / part)
    commit = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                            check=False).stdout.strip()
    with open(V2 / "CHANGES.md", "a") as file:
        file.write(f"## {date.today().isoformat()} {a.reason.strip()}\n\nbased on commit {commit or 'unknown'}\n\n"
                   + "".join(f"* {note}\n" for note in notes) + "\n")
    print(f"updated {V2}; review it with git diff and commit it together with the code")
    return 0


if __name__ == "__main__":
    sys.exit(main())
