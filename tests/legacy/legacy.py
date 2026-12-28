#!/usr/bin/env python3
"""Run the original MPRA pipeline (FLASH2, minimap2, Perl, Python 3.9, R) as its WDL tasks did.

The scripts are the unmodified copies in tests/legacy/frozen and legacy/. The tools come from the
containers the lab used at the time, found through two environment variables:

    MPRASUITE_CONTAINERS   directory with the images named in VERSIONS and MODELS, as NAME.sif or
                           extracted directories called NAME
    APPTAINER              the apptainer or singularity program; default: the one on PATH

Command line, to run one step of an old version on your own data:

    legacy.py match --version v1.0.0 --reads1 R1.fq.gz --reads2 R2.fq.gz --reference ref.fa.gz --outdir DIR
    legacy.py count --version v1.0.0 --dictionary D --samples samples.tsv --fastq-dir DIR --outdir DIR
    legacy.py model --version 2022-12-paired --counts F --attributes F --condition F --outdir DIR

Two settings differ from the WDL on purpose:
  * FLASH2 runs with one thread. With more, it writes merged reads in the order its threads finish, and
    pull_barcodes.pl up to v1.0.2 reuses the linker position of the previous read when a read has no
    linker, so its output depends on that order.
  * The locale is set to en_US.UTF-8 instead of being inherited. It decides how `sort` orders two
    equally good alignments, and so which one is reported. The sorted file kept from the OL26 run is in
    en_US.UTF-8 order and not in C order.
"""

from __future__ import annotations

import argparse
import gzip
import os
import shlex
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FROZEN = ROOT / "tests" / "legacy" / "frozen"
LOCALE = "en_US.UTF-8"


@dataclass(frozen=True)
class Version:
    """What differs between the releases of the matching and counting pipelines."""

    container: str
    pull_barcodes: Path   # directory of pull_barcodes.pl
    match_scripts: Path   # directory of the other matching scripts
    count_scripts: Path
    flash: str            # FLASH2 options besides read and fragment length
    tag: str              # "MD" or "cs", the alignment tag kept in the dictionary
    layout_options: int   # how many of barcode length, linker sizes and barcode offset pull_barcodes.pl takes


_V100, _V102 = (FROZEN / f"MPRA_oligo_barcode_pipeline_{v}" for v in ("v1.0.0", "v1.0.2"))
_MATCH, _COUNT = (ROOT / "legacy" / step / "scripts" for step in ("MPRAmatch", "MPRAcount"))
VERSIONS = {
    "v1.0.0": Version("mpra_2.17.3", _V100, _V100, _V100, "-s 20", "MD", 0),
    "v1.0.2": Version("mpra_oligo_barcode", _V102, _V102, _V102, "-s 25", "cs", 3),
    # MPRASuite release v1.0 has the pull_barcodes.pl of v1.0.2; its other scripts are those of the dev
    # tree (see `git show v1.0:MPRAmatch/scripts/...`)
    "v1.0": Version("mprasuite_v1", _V102, _MATCH, _COUNT, "-s 25", "cs", 3),
    "dev": Version("mprasuite_v1", _MATCH, _MATCH, _COUNT, "-s 25 -m 10", "cs", 4),
}

MODEL_CONTAINER = "tag_analysis"  # R 4.1.2, DESeq2 1.34.0: made the ENCODE files
MODELS = {  # version: (script, extra arguments of run_mpramodel.R)
    "1.0.3.0": (FROZEN / "MPRAmodel" / "MPRAmodel_v1.0.3.0_6a49cec.R", []),
    "2022-12-paired": (FROZEN / "MPRAmodel" / "MPRAmodel_20221220_5c7386f.R", ["paired=T"]),
    "dev": (ROOT / "legacy" / "MPRAmodel" / "MPRAmodel.R", ["paired=F"]),
}


@dataclass(frozen=True)
class Layout:
    """Read layout; the defaults are those of the WDL. `barcode_offset` is 0-based."""

    orientation: int = 2
    barcode_length: int = 20
    link_size: int = 38
    end_link_size: int = 16
    barcode_offset: int = 0


class Container:
    """Runs shell commands in one of the images and records them in `log`."""

    def __init__(self, name: str, workdir: Path, log: list[str] | None = None):
        root = os.environ.get("MPRASUITE_CONTAINERS")
        if not root:
            raise SystemExit("set MPRASUITE_CONTAINERS to the directory that holds the legacy containers")
        images = [p for p in (Path(root) / f"{name}.sif", Path(root) / name) if p.exists()]
        if not images:
            raise SystemExit(f"{root} has neither {name}.sif nor a directory {name}")
        self.program = os.environ.get("APPTAINER") or shutil.which("apptainer") or shutil.which("singularity")
        if not self.program:
            raise SystemExit("apptainer is not on PATH; set APPTAINER to the program")
        self.name, self.image, self.workdir, self.log = name, images[0], Path(workdir).resolve(), log
        self.workdir.mkdir(parents=True, exist_ok=True)

    def run(self, *commands: str) -> str:
        """Run command lines in the working directory, stopping at the first failure; return their output."""
        script = "\n".join(commands)
        # the file systems of all absolute paths in the commands must be visible in the container
        paths = [self.workdir, ROOT, *(Path(word) for word in shlex.split(script, comments=False) if word.startswith("/"))]
        roots = {f"/{p.parts[1]}" for p in paths if len(p.parts) > 1}
        binds = sorted(r for r in roots if Path(r).is_dir() and r not in ("/usr", "/bin", "/dev", "/proc", "/tmp"))
        full = [self.program, "exec", *(f"--bind={b}" for b in binds), f"--pwd={self.workdir}", str(self.image),
                "env", f"LC_ALL={LOCALE}", "bash", "-exuo", "pipefail", "-c", script]
        if self.log is not None:
            self.log += [f"[{self.name}] {command}" for command in commands]
        done = subprocess.run(full, capture_output=True, text=True, errors="replace", check=False)
        if done.returncode:
            raise RuntimeError(f"{self.name} in {self.workdir}: exit status {done.returncode}; the last lines were\n"
                               f"{done.stderr[-3000:]}")
        return done.stdout


def _absolute(*paths) -> list[str]:
    return [shlex.quote(str(Path(p).resolve())) for p in paths]


def match(version: str, reads1, reads2, reference, name: str, work, *, attributes=None, layout=Layout(),
          threads=4, log=None) -> dict[str, Path]:
    """The MPRAmatch workflow. Returns its files by role; all intermediate files stay in `work`."""
    v = VERSIONS[version]
    box = Container(v.container, work, log)
    r1, r2, ref = _absolute(reads1, reads2, reference)
    pull_barcodes, scripts = (shlex.quote(str(path)) for path in (v.pull_barcodes / "pull_barcodes.pl", v.match_scripts))
    extra = [layout.barcode_length, layout.link_size, layout.end_link_size, layout.barcode_offset + 1][:v.layout_options]
    if v.layout_options < 4 and layout.barcode_offset or not v.layout_options and layout != Layout(layout.orientation):
        raise ValueError(f"{version} has no option for {layout}")
    m, mapped = f"{name}.merged", f"{name}.merged.match.enh.mapped"

    tags = "--MD --eqx --cs=long" if v.tag == "MD" else "--eqx --cs=short"
    sam2mpra = "SAM2MPRA.pl" if v.tag == "MD" else "SAM2MPRA_cs.pl"
    satmut = f"-S -A {_absolute(attributes)[0]}" if attributes else ""
    box.run(
        f"flash2 -r 250 -f 274 {v.flash} -o {m} -t 1 {r1} {r2} > {m}.flash.log",
        f"perl {pull_barcodes} {m}.extendedFrags.fastq {layout.orientation} {m} TCTAGA AGTG CGTC 100 50 210 "
        f"{' '.join(map(str, extra))}",
        f"""awk '{{print ">"$1"#"$3"\\n"$4}}' {m}.match > {m}.match.enh.fa""",
        f"minimap2 --for-only -Y --secondary=no -m 10 -n 1 -t {threads} --end-bonus 12 -O 5 -E 1 -k 10 -2K50m "
        f"{tags} -c -a {ref} {m}.match.enh.fa > {m}.match.enh.sam 2> {m}.match.enh.log",
        f"perl {scripts}/{sam2mpra} -C {m}.match.enh.sam {mapped} > /dev/null 2> {m}.sam2mpra.log",
        f"sort -k2 {mapped} > {mapped}.barcode.sort",
        f"perl {scripts}/Ct_seq.pl {mapped}.barcode.sort 2 4 > {mapped}.barcode.ct",
        f"perl {scripts}/parse_map.pl {satmut} {mapped}.barcode.ct > {mapped}.barcode.ct.parsed",
        f"""awk '($5 == 0)' {mapped}.barcode.ct | awk '{{ct[$2]++;cov[$2]+=$4;}} """
        f"""END {{for(i in ct) print i"\\t"ct[i]"\\t"cov[i]}}' > {mapped}.barcode.ct.plothist""",
        f"""awk '{{ct[$4]++}}END{{for (i in ct)print i "\\t" ct[i]}}' {mapped}.barcode.ct | sort -k1n """
        f"""> {mapped}.barcode.ct.hist""",
    )
    work = Path(work)
    return {"dictionary": work / f"{mapped}.barcode.ct.parsed", "plothist": work / f"{mapped}.barcode.ct.plothist",
            "hist": work / f"{mapped}.barcode.ct.hist", "match": work / f"{m}.match", "reject": work / f"{m}.reject",
            "merged": work / f"{m}.extendedFrags.fastq", "mapped": work / mapped}


# The awk program of the WDL task make_count_table. Its unset variable leaves the second column empty.
_STATS = {
    "MD": """{if(NR%7==1){sum=0;good=0}
      if(NR%7==1){printf "%s\\t",$3; printf "%s\\t",NAME;}
      if(NR%7==3){sum+=$3}
      if(NR%7==4){printf "%0.f\\t", $2; printf "%0.f\\t", $3;sum+=$3;good+=$3;}
      if(NR%7==5){sum+=$3}
      if(NR%7==6){sum+=$3}
      if(NR%7==0){printf "%0.f\\t", sum; printf "%.2f\\n", good/(sum)*100;}
      }""",
    "cs": """{if(NR%7==1){sum=0;good=0;bc=0;over=0;}
      if(NR%7==1){printf "%s\\t",$3; printf "%s\\t", NAME;}
      if(NR%7==3){sum+=3;bc+=$2;over+=$3;}
      if(NR%7==4){printf "%0.f\\t", $2; printf "%0.f\\t", $3;good+=$3;sum+=$3;bc+=$2;over+=$3;}
      if(NR%7==5){sum+=$3;bc+=$2;over+=$3;}
      if(NR%7==6){sum+=$3;bc+=$2;over+=$3;}
      if(NR%7==0){printf "%0.f\\t", sum; printf "%.2f\\t", good/(sum)*100; printf "%0.f\\t", bc; printf "%0.f\\t", over; printf "%.2f\\n", good/(over)*100}
      }""",
}


def read_samples(path) -> list[tuple[str, str, str]]:
    return [tuple(line.split("\t")) for line in Path(path).read_text().splitlines()]


def count(version: str, dictionary, samples, fastqs: dict[str, list[Path]], name: str, work, *, orientation=2,
          barcode_length=20, log=None) -> dict[str, Path]:
    """The MPRAcount workflow without its figures. `fastqs` lists the files of every replicate."""
    v = VERSIONS[version]
    box = Container(v.container, work, log)
    work, scripts, (dictionary,) = Path(work), shlex.quote(str(v.count_scripts)), _absolute(dictionary)
    samples = read_samples(samples)
    commands = []
    for sample, *_ in samples:
        fastq = work / f"{sample}.fastq.gz"
        with open(fastq, "wb") as out:  # lanes were concatenated before the workflow started
            out.writelines(Path(lane).read_bytes() for lane in fastqs[sample])
        options = f"{dictionary} {sample} {orientation}" if v.tag == "MD" else f"{sample} {orientation} {barcode_length}"
        commands += [f"python {scripts}/make_counts.py {fastq.name} {options}",
                     f"perl {scripts}/associate_tags.pl {sample}.match {dictionary} {sample}.tag {orientation}"]
    names = ",".join(sample for sample, *_ in samples)
    tags = ",".join(f"{sample}.tag" for sample, *_ in samples)
    compile_bc = "compile_bc.pl" if v.tag == "MD" else "compile_bc_cs.pl"
    (work / f"{name}_condition.txt").write_text("".join(f"{sample}\t{cell}\n" for sample, cell, _ in samples))
    # v1.0.0 has no bc_raw.R; the per-cell files of that time were made with the later script
    raw = v.count_scripts / "bc_raw.R"
    if not raw.exists():
        raw = VERSIONS["v1.0.2"].count_scripts / "bc_raw.R"
    box.run(*commands, f"python {scripts}/make_infile.py {names} {tags} {name}",
            f"perl {scripts}/{compile_bc} -ECSM -A 0.05 {name}_samples.txt {name}.count > {name}.log",
            f"awk {shlex.quote(_STATS[v.tag].replace('NAME', name))} {name}.log > {name}.stats",
            f"Rscript {shlex.quote(str(raw))} {name}_condition.txt {name}.count {name} .")
    cells = [cell for cell in dict.fromkeys(cell for _, cell, _ in samples) if cell != "DNA"]
    return {"count": work / f"{name}.count", "stats": work / f"{name}.stats", "log": work / f"{name}.log",
            "condition": work / f"{name}_condition.txt", **{cell: work / f"{name}_{cell}.counts" for cell in cells}}


def model(version: str, counts, attributes, condition, name: str, work, *, negative="negCtrl", positive="expCtrl",
          method=None, plots=False, log=None) -> list[Path]:
    """MPRAmodel.R through run_mpramodel.R. Returns the files in results/."""
    script, extra = MODELS[version]
    box = Container(MODEL_CONTAINER, work, log)
    counts, attributes, condition, script, wrapper = _absolute(
        counts, attributes, condition, script, ROOT / "tests" / "legacy" / "run_mpramodel.R")
    options = [f"proj={name}", f"neg={negative}", f"pos={positive}", f"plots={'T' if plots else 'F'}", *extra]
    if method:
        options.append(f"method={method}")
    box.run(f"Rscript {wrapper} script={script} counts={counts} attributes={attributes} condition={condition} "
            f"{' '.join(options)} > model.log 2>&1 && grep -q LEGACY_MODEL_DONE model.log")
    return sorted((Path(work) / "results").iterdir())


def r_oligo_table(path, work) -> Path:
    """A count table for run_mpramodel.R, which takes one by barcode, or one by oligo as R writes it: without a name
    for the first column."""
    path = plain_copy(path, work)
    with open(path) as source:
        header = source.readline()
        if not header.startswith("Oligo\t"):
            return path
        copy = Path(work) / "oligo_counts.out"
        with open(copy, "w") as out:
            out.write(header.removeprefix("Oligo\t"))
            shutil.copyfileobj(source, out)
    return copy


def plain_copy(path, work) -> Path:
    """An uncompressed copy of a gzipped file for scripts that read plain text only."""
    path = Path(path)
    if path.suffix != ".gz":
        return path
    Path(work).mkdir(parents=True, exist_ok=True)
    copy = Path(work) / path.stem
    with gzip.open(path, "rb") as source, open(copy, "wb") as out:
        shutil.copyfileobj(source, out)
    return copy


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    steps = parser.add_subparsers(dest="step", required=True)
    for step, versions in (("match", VERSIONS), ("count", VERSIONS), ("model", MODELS)):
        sub = steps.add_parser(step)
        sub.add_argument("--version", required=True, choices=versions)
        sub.add_argument("--id", default="LIB")
        sub.add_argument("--outdir", required=True, type=Path)
        for option in {"match": ("reads1", "reads2", "reference"), "count": ("dictionary", "samples", "fastq-dir"),
                       "model": ("counts", "attributes", "condition")}[step]:
            sub.add_argument(f"--{option}", required=True, type=Path)
        if step == "match":
            sub.add_argument("--attributes", type=Path, help="saturation-mutagenesis mode")
            sub.add_argument("--threads", type=int, default=4, help="for minimap2; FLASH2 always gets one, see above")
        if step == "model":
            sub.add_argument("--negative", default="negCtrl")
            sub.add_argument("--positive", default="expCtrl")
    a = parser.parse_args()
    log = []
    if a.step == "match":
        files = match(a.version, a.reads1, a.reads2, a.reference, a.id, a.outdir, attributes=a.attributes, threads=a.threads,
                      log=log)
    elif a.step == "count":
        fastqs = {sample: sorted(a.fastq_dir.glob(f"{sample}*.fastq.gz")) for sample, *_ in read_samples(a.samples)}
        if missing := [sample for sample, found in fastqs.items() if not found]:
            raise SystemExit(f"{a.fastq_dir} has no SAMPLE*.fastq.gz for: {', '.join(missing)}")
        files = count(a.version, plain_copy(a.dictionary, a.outdir), a.samples, fastqs, a.id, a.outdir, log=log)
    else:
        files = model(a.version, r_oligo_table(a.counts, a.outdir), a.attributes, a.condition, a.id, a.outdir,
                      negative=a.negative, positive=a.positive, log=log)
    print("\n".join(log))
    print("\n".join(map(str, files.values() if isinstance(files, dict) else files)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
