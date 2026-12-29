"""`mprasuite simulate`: a synthetic MPRA library with known truth, for tests and benchmarks.

Read 1 starts at the barcode. The layout follows the constants in the legacy pull_barcodes.pl and was
checked against OL26 reads (ENCSR466AMS):

    barcode (20) | TCTAGA...AGTG (38) | reverse complement of the oligo (~200) | CGTC... (16)

The library contains what real ones do: ref/alt pairs in one to three windows, indel variants, a second
haplotype, oligos that share one sequence (named "(id1;id2)" in the reference), controls, and optionally
a saturation-mutagenesis block. Molecules carry synthesis errors; reads carry sequencing errors and the
artefacts listed in READ_ARTEFACTS. The class of every read is the last field of its name.

All random numbers come from numpy's RandomState, whose streams are frozen: a seed gives the same library
with every numpy version. The design, the molecules, the reads and the counts use separate streams, so
asking for more reads does not change the oligos.
"""

from __future__ import annotations

import gzip
import json
from contextlib import ExitStack
from pathlib import Path

import click
import numpy as np

BARCODE_LINKER = "TCTAGA"
LINKER = BARCODE_LINKER + "GGTTCGTCGACGCGATCGCAGGAGCCGC" + "AGTG"
END_LINKER = "CGTCAAGCGGCCAGTT"
ADAPTER_1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"  # what read 1 runs into when the insert is short
ADAPTER_2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"

BARCODE_LENGTH = 20
OLIGO_LENGTH = 200
COUNT_READ_LENGTH = 26  # barcode plus the first six bases of the linker, as sequenced for OL26

WINDOWS = {"wL": ("left", 50), "wC": ("center", 100), "wR": ("right", 150)}  # bases before the variant
NEGATIVE, POSITIVE, EMVAR = "negCtrl", "expCtrl", "emvarCtrl"

ATTRIBUTES = ["ID", "SNP", "chr", "pos", "ref_allele", "alt_allele", "allele", "window", "strand", "project",
              "haplotype"]
SATMUT_ATTRIBUTES = ["sat_ref_parent", "sat_ref", "sat_mut"]

# Fraction of reads with each artefact; the rest differ from their molecule by sequencing errors only.
READ_ARTEFACTS = {
    "swap": 0.005,      # barcode joined to the oligo of another molecule (template switch in the linker)
    "fusion": 0.005,    # the oligo changes to that of another molecule half way
    "nolinker": 0.005,  # TCTAGA destroyed by a substitution
    "foreign": 0.005,   # unrelated sequence without any linker
    "uncalled": 0.01,   # N bases
    "short": 0.01,      # read cut short
}
# Fraction of molecules with each defect, besides scattered synthesis errors.
MOLECULE_DEFECTS = {
    "barcode_indel": 0.02,  # barcode of 18, 19, 21 or 22 bases, which moves the linker
    "truncated": 0.02,      # 20 to 170 bases missing from the oligo
    "unlisted": 0.01,       # an oligo that is not in the reference
    "linker_error": 0.01,   # a substitution in AGTG or CGTC, the landmarks used to cut out the oligo
}
SYNTHESIS_ERRORS = {"substitution": 0.0005, "deletion": 0.0010, "insertion": 0.0002}  # per base

# Read counts of the two oligos planted on one barcode. The legacy limit is 10%, or 50% between
# mutants of one saturation-mutagenesis parent.
SHARED_BARCODE_READS = [(10, 10), (20, 10), (20, 3), (20, 2), (10, 1), (19, 2), (30, 3), (30, 4), (20, 1)]
SATMUT_SHARED_READS = [(10, 1), (10, 2), (10, 5), (10, 6), (20, 10), (20, 11)]
HOMOPOLYMER_OLIGOS = {"A": 12, "C": 3, "G": 8, "T": 2}  # distinct oligos seen with each homopolymer barcode

QUALITY_ERROR = np.zeros(64)
for _q in (2, 11, 25, 37):  # the four quality levels of a NovaSeq
    QUALITY_ERROR[_q] = 10 ** (-_q / 10)

_BASES = np.frombuffer(b"ACGTN", np.uint8)
_CODE = np.full(256, 4, np.uint8)
_CODE[_BASES] = np.arange(5)
_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
_CHUNK = 20_000  # reads made at a time


def revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def _random_seq(rng, n: int) -> str:
    return "".join("ACGT"[i] for i in rng.randint(0, 4, n))


def _other_base(rng, base: str) -> str:
    return [b for b in "ACGT" if b != base][rng.randint(3)]


# --- library design -------------------------------------------------------------------------------


def _allele_oligos(genome, at, ref, alt, before):
    """Ref and alt oligos with `before` bases left of the variant; the longer allele fills 200 bases."""
    after = OLIGO_LENGTH - before - max(len(ref), len(alt))
    left, right = genome[at - before:at], genome[at + len(ref):at + len(ref) + after]
    return left + ref + right, left + alt + right


def design_library(rng, variants: int, satmut_positions: int, cells: list[str]):
    """Return attribute rows, {oligo id: sequence} and {oligo id: log2 activity per cell type}.

    One in three variants is measured in three windows, and has a neighbour 100 bases away whose right
    window is the same stretch of genome as its own left window. One in ten has a second haplotype.
    """
    repeat = _random_seq(rng, 90)  # a repeat family: several loci carry a diverged copy
    rows, sequences, activity = [], {}, {}

    def add(oligo, seq, lfc, **attributes):
        rows.append({**dict.fromkeys(ATTRIBUTES + SATMUT_ATTRIBUTES, "NA"), "strand": "fwd",
                     "haplotype": "ref", "ID": oligo, **attributes})
        sequences[oligo] = seq
        activity[oligo] = np.round(lfc, 4)

    def add_pair(genome, chrom, pos, at, ref, alt, window, project, lfc, skew, haplotype="ref", suffix=""):
        snp = f"{chrom}:{pos}:{ref}:{alt}"
        name, before = WINDOWS[window]
        for allele, seq, effect in zip(("ref", "alt"), _allele_oligos(genome, at, ref, alt, before), (0, skew)):
            add(f"{snp}:{'R' if allele == 'ref' else 'A'}:{window}{suffix}", seq, lfc + effect, SNP=snp,
                chr=chrom, pos=pos, ref_allele=ref, alt_allele=alt, allele=allele, window=name,
                project=project, haplotype=haplotype)

    satmut_parent = None
    used_loci: set[tuple[int, int]] = set()

    def unique_locus() -> tuple[int, int]:
        while True:
            locus = (1 + int(rng.randint(22)), 1_000_000 + int(rng.randint(200_000_000)))
            if locus not in used_loci:
                used_loci.add(locus)
                return locus

    for i in range(variants):
        chrom, pos = unique_locus()
        at = 300
        genome = _random_seq(rng, 700)
        if i % 5 == 4:
            copy = "".join(_other_base(rng, b) if rng.random_sample() < 0.1 else b for b in repeat)
            genome = genome[:at + 5] + copy + genome[at + 5 + len(copy):]
        ref = genome[at]
        if i % 8 == 3:
            ref = genome[at:at + 2 + rng.randint(4)]
            alt = ref[0]
        elif i % 8 == 6:
            alt = ref + _random_seq(rng, 1 + rng.randint(4))
        else:
            alt = _other_base(rng, ref)
        project = EMVAR if i % 12 == 11 else "GWAS"
        active = rng.random_sample() < 0.35
        lfc = rng.normal(1.8, 0.8) * active + rng.normal(0, 0.15, len(cells))
        skew = rng.normal(0, 1.2) * (active and rng.random_sample() < 0.5) + rng.normal(0, 0.02, len(cells))
        windows = list(WINDOWS) if i % 3 == 0 else ["wC"]
        for window in windows:
            add_pair(genome, chrom, pos, at, ref, alt, window, project, lfc * (1 if window == "wC" else 0.6), skew)
        if i % 3 == 0 and len(ref) == len(alt):
            base = genome[at + 100]
            for window in windows:
                add_pair(genome, chrom, pos + 100, at + 100, base, _other_base(rng, base), window, project,
                         lfc * (1 if window == "wC" else 0.6), 0)
        if i % 10 == 1:
            near = at + 24
            other = _other_base(rng, genome[near])
            add_pair(genome[:near] + other + genome[near + 1:], chrom, pos, at, ref, alt, "wC", project, lfc, skew,
                     haplotype="alt", suffix=f":Alt_{chrom}-{pos + 24}-A")
        if satmut_parent is None and i % 3 and len(ref) == len(alt):
            satmut_parent = (f"{chrom}:{pos}:{ref}:{alt}", _allele_oligos(genome, at, ref, alt, 100))

    for project, n, mean, sd in ((NEGATIVE, max(20, variants // 5), 0, 0.05), (POSITIVE, max(8, variants // 12), 4, 1)):
        for _ in range(n):
            chrom, pos = unique_locus()
            name = f"{chrom}:{pos}:NA:NA"
            add(name, _random_seq(rng, OLIGO_LENGTH), rng.normal(mean, sd, len(cells)), SNP=name, chr=chrom,
                pos=pos, project=project)

    if satmut_positions:
        # Both alleles of one variant are saturated, so a mutant of one can be the other one's parent.
        if satmut_parent is None:
            raise ValueError("a saturation-mutagenesis block needs at least two variants")
        snp, parents = satmut_parent
        first = OLIGO_LENGTH // 2 - satmut_positions // 2
        positions = range(first, first + satmut_positions)
        effect = {p: rng.normal(-1.2, 0.5) if abs(p - OLIGO_LENGTH // 2) < 5 else 0.0 for p in positions}
        lfc = rng.normal(2.5, 0.3, len(cells))
        for allele, parent in zip("RA", parents):
            parent_id = f"{snp}:{allele}:wC"
            common = {"project": "Sat", "haplotype": "NA", "sat_ref_parent": f"{snp}:wC", "sat_ref": parent_id}
            add(f"{parent_id}:m0", parent, lfc, sat_mut="m0", **common)
            for p in positions:
                for base in "ACGT".replace(parent[p], ""):
                    mutation = f"m{parent[p]}{p + 1}{base}"
                    add(f"{parent_id}:{mutation}", parent[:p] + base + parent[p + 1:], lfc + effect[p],
                        sat_mut=mutation, **common)
        for row in rows:  # as in OL50, some controls serve two purposes
            if row["project"] == POSITIVE and row["pos"] % 3 == 0:
                row["project"] = f"{EMVAR},{POSITIVE}"
    return rows, sequences, activity


def collapse_reference(sequences: dict[str, str]) -> dict[str, str]:
    """Reference with one entry per distinct sequence; ids that share one become "(id1;id2)"."""
    by_sequence = {}
    for oligo, seq in sequences.items():
        by_sequence.setdefault(seq, []).append(oligo)
    return {ids[0] if len(ids) == 1 else f"({';'.join(ids)})": seq for seq, ids in by_sequence.items()}


# --- molecules ------------------------------------------------------------------------------------


def _synthesise(rng, oligo: str) -> tuple[str, int]:
    """The oligo with synthesis errors, and their number."""
    bases, errors = list(oligo), 0
    for kind, rate in SYNTHESIS_ERRORS.items():
        for at in sorted(rng.randint(0, len(oligo), rng.poisson(rate * len(oligo)))):
            errors += 1
            if kind == "substitution":
                bases[at] = _other_base(rng, oligo[at])
            elif kind == "deletion":
                bases[at] = ""
            else:
                bases[at] += "ACGT"[rng.randint(4)]
    return "".join(bases), errors


class Molecule:
    """One barcoded plasmid clone. `planted` clones give exactly `reads` error-free reads."""

    __slots__ = ("barcode", "end", "errors", "insert", "kind", "linker", "oligo", "planted", "reads")

    def __init__(self, barcode, oligo, insert, errors=0, kind="regular", reads=0, planted=False):
        self.barcode, self.oligo, self.insert, self.errors, self.kind = barcode, oligo, insert, errors, kind
        self.linker, self.end, self.reads, self.planted = LINKER, END_LINKER, reads, planted

    def amplicon(self, insert=None) -> str:
        return self.barcode + self.linker + revcomp(insert or self.insert) + self.end

    def called_barcodes(self) -> tuple[str, str]:
        """The barcode as `match` reports it: the first 20 bases, which is what the tag reads show. And as the
        presets of earlier releases report it: the 20 bases before the linker, if the barcode is longer."""
        read, extra = self.barcode + self.linker, max(0, len(self.barcode) - BARCODE_LENGTH)
        return read[:BARCODE_LENGTH], read[extra:extra + BARCODE_LENGTH]


def _planted_molecules(rng, reference: dict[str, str], satmut_ids: list[str]) -> list[Molecule]:
    ids = list(reference)
    planted = []

    def clone(barcode, oligo, reads, kind, error=False):
        insert = reference[oligo]
        if error:
            at = 30 + rng.randint(40)
            insert = insert[:at] + _other_base(rng, insert[at]) + insert[at + 1:]
        planted.append(Molecule(barcode, oligo, insert, int(error), kind, reads, planted=True))

    # In saturation mode the limit also depends on whether both oligos align without errors.
    for kind, group, reads in (("shared", ids, SHARED_BARCODE_READS), ("shared_satmut", satmut_ids, SATMUT_SHARED_READS)):
        for error in (False, True):
            for major, minor in reads if len(group) > 1 else ():
                barcode = _random_seq(rng, BARCODE_LENGTH)
                first, second = (group[k] for k in rng.permutation(len(group))[:2])
                clone(barcode, first, major, kind)
                clone(barcode, second, minor, kind, error)
    for base, n in HOMOPOLYMER_OLIGOS.items():
        for k in rng.permutation(len(ids))[:n]:
            clone(base * BARCODE_LENGTH, ids[k], 1 + rng.randint(2), "homopolymer")
    return planted


def make_molecules(rng, reference: dict[str, str], n: int, satmut_ids: list[str]) -> list[Molecule]:
    ids = list(reference)
    weight = rng.gamma(4.0, 1.0, len(ids))
    weight[rng.permutation(len(ids))[:len(ids) // 100]] = 0  # lost during synthesis or cloning
    chosen = np.searchsorted(np.cumsum(weight) / weight.sum(), rng.random_sample(n), side="right")
    defects = ["regular", *MOLECULE_DEFECTS]
    limits = np.cumsum([1 - sum(MOLECULE_DEFECTS.values()), *MOLECULE_DEFECTS.values()])
    defect = np.searchsorted(limits, rng.random_sample(n), side="right").clip(max=len(defects) - 1)
    barcodes = _BASES[rng.randint(0, 4, (n, BARCODE_LENGTH))].tobytes().decode()

    molecules = _planted_molecules(rng, reference, satmut_ids)
    for i in range(n):
        kind, oligo = defects[defect[i]], ids[min(chosen[i], len(ids) - 1)]
        barcode = barcodes[i * BARCODE_LENGTH:(i + 1) * BARCODE_LENGTH]
        insert, errors = _synthesise(rng, reference[oligo])
        molecule = Molecule(barcode, oligo, insert, errors, kind)
        if kind == "barcode_indel":
            molecule.barcode = (barcode + _random_seq(rng, 2))[:[18, 19, 21, 22][rng.randint(4)]]
        elif kind == "truncated":
            size = 20 + rng.randint(151)
            at = rng.randint(0, len(insert) - size + 1)
            molecule.insert, molecule.errors = insert[:at] + insert[at + size:], errors + size
        elif kind == "unlisted":
            molecule.oligo, molecule.insert = "*", _random_seq(rng, OLIGO_LENGTH)
        elif kind == "linker_error":
            at = rng.randint(4)
            if rng.randint(2):
                molecule.linker = LINKER[:34 + at] + _other_base(rng, LINKER[34 + at]) + LINKER[35 + at:]
            else:
                molecule.end = END_LINKER[:at] + _other_base(rng, END_LINKER[at]) + END_LINKER[at + 1:]
        molecules.append(molecule)
    return molecules


# --- reads ----------------------------------------------------------------------------------------


def _artefact(rng, name: str, molecule: Molecule, other: Molecule) -> str:
    if name == "swap":
        return molecule.amplicon(other.insert)
    if name == "fusion":
        at = min(len(molecule.insert), len(other.insert)) // 2 + rng.randint(-30, 31)
        return molecule.amplicon(molecule.insert[:at] + other.insert[at:])
    if name == "nolinker":
        at = len(molecule.barcode) + rng.randint(len(BARCODE_LINKER))
        amplicon = molecule.amplicon()
        return amplicon[:at] + _other_base(rng, amplicon[at]) + amplicon[at + 1:]
    if name == "foreign":
        return _random_seq(rng, 274)
    return molecule.amplicon()


def _templates(amplicons: list[str], adapter: str, length: int) -> np.ndarray:
    """The first `length` bases of every amplicon as base codes; short ones continue into the adapter."""
    tail = adapter + "G" * length
    text = "".join((a + tail)[:length] for a in amplicons)
    return _CODE[np.frombuffer(text.encode(), np.uint8)].reshape(len(amplicons), length)


def _sequence(rng, bases: np.ndarray, clean: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Draw base qualities, falling along the read, and substitute bases at the rate each one states."""
    late = np.arange(bases.shape[1]) / max(bases.shape[1], 1)
    draw = rng.random_sample(bases.shape)
    quality = np.full(bases.shape, 37, np.uint8)
    quality[draw < 0.04 + 0.08 * late] = 25
    quality[draw < 0.01 + 0.03 * late] = 11
    quality[clean] = 37
    wrong = rng.random_sample(bases.shape) < QUALITY_ERROR[quality]
    wrong[clean] = False
    bases[wrong] = (bases[wrong] + rng.randint(1, 4, int(wrong.sum()))) % 4
    return bases, quality


def _write_fastq(out, names, bases, quality, lengths):
    width = bases.shape[1]
    seq, qual = _BASES[bases].tobytes(), (quality + 33).tobytes()
    out.write(b"".join(
        b"@%s\n%s\n+\n%s\n" % (name, seq[i * width:i * width + n], qual[i * width:i * width + n])
        for i, (name, n) in enumerate(zip(names, lengths))))


def _open_gz(stack: ExitStack, path: Path):
    """A gzip file without a time stamp, closed by `stack`."""
    raw = stack.enter_context(path.open("wb"))
    return stack.enter_context(gzip.GzipFile("", "wb", compresslevel=2, fileobj=raw, mtime=0))


def write_match_reads(rng, molecules: list[Molecule], n_reads: int, read_length: int, lanes: list[tuple[Path, Path]]):
    """Write the paired reads. Returns the number of reads of each class and sets `reads` of every molecule."""
    planted = np.array([m.reads for m in molecules])
    if n_reads <= planted.sum():
        raise ValueError(f"--reads must be larger than {planted.sum()}, the number of planted reads")
    free = np.array([not m.planted for m in molecules])
    weight = rng.gamma(1.2, 1.0, len(molecules)) * free
    drawn = rng.multinomial(n_reads - planted.sum(), weight / weight.sum())
    order = rng.permutation(np.repeat(np.arange(len(molecules)), planted + drawn))
    for molecule, extra in zip(molecules, drawn):
        molecule.reads += int(extra)

    names = ["regular", *READ_ARTEFACTS, "clean"]
    limits = np.cumsum([1 - sum(READ_ARTEFACTS.values()), *READ_ARTEFACTS.values()])
    kind = np.searchsorted(limits, rng.random_sample(n_reads), side="right").clip(max=len(READ_ARTEFACTS))
    kind[~free[order]] = names.index("clean")
    partner = rng.permutation(np.flatnonzero(free))

    amplicons, template = [m.amplicon() for m in molecules], order.copy()
    for at in np.flatnonzero((kind > 0) & (kind < names.index("uncalled"))):
        molecule, other = molecules[order[at]], molecules[partner[at % len(partner)]]
        template[at] = len(amplicons)
        amplicons.append(_artefact(rng, names[kind[at]], molecule, other))
    forward = _templates(amplicons, ADAPTER_1, read_length)
    reverse = _templates([revcomp(a) for a in amplicons], ADAPTER_2, read_length)

    lane_size = -(-n_reads // len(lanes))
    for lane, paths in enumerate(lanes):
        with ExitStack() as stack:
            files = [_open_gz(stack, p) for p in paths]
            for start in range(lane * lane_size, min(n_reads, (lane + 1) * lane_size), _CHUNK):
                rows = np.arange(start, min(n_reads, (lane + 1) * lane_size, start + _CHUNK))
                clean = kind[rows] == names.index("clean")
                for mate, (templates, out) in enumerate(zip((forward, reverse), files), start=1):
                    bases, quality = _sequence(rng, templates[template[rows]], clean)
                    lengths = np.full(len(rows), read_length)
                    cut = kind[rows] == names.index("short")
                    lengths[cut] = rng.randint(30, read_length, int(cut.sum()))
                    unknown = rng.random_sample(bases.shape) < 0.04
                    unknown &= (kind[rows] == names.index("uncalled"))[:, None]
                    bases[unknown], quality[unknown] = 4, 2
                    _write_fastq(out, [b"SIM:%d:%d:%s %d:N:0:ACGTACGT" % (lane + 1, r, names[kind[r]].encode(), mate)
                                       for r in rows], bases, quality, lengths)
    return {name: int((kind == i).sum()) for i, name in enumerate(names)}


def write_count_reads(rng, molecules, rate: np.ndarray, noise: float, paths: list[Path]) -> int:
    """Write one replicate of barcode reads. `rate` is the expected count of every molecule."""
    counts = rng.poisson(rate * rng.gamma(noise, 1.0 / noise, len(molecules)))
    reads = rng.permutation(np.repeat(np.arange(len(molecules)), counts))
    junk = len(reads) // 100  # barcodes that are not in the library
    amplicons = [(m.barcode + m.linker)[:COUNT_READ_LENGTH] for m in molecules]
    amplicons += [_random_seq(rng, BARCODE_LENGTH) + BARCODE_LINKER for _ in range(junk)]
    reads = rng.permutation(np.concatenate([reads, np.arange(junk) + len(molecules)]))
    templates = _templates(amplicons, ADAPTER_1, COUNT_READ_LENGTH)
    lane_size = -(-len(reads) // len(paths))
    for lane, path in enumerate(paths):
        with ExitStack() as stack:
            out = _open_gz(stack, path)
            for start in range(lane * lane_size, min(len(reads), (lane + 1) * lane_size), _CHUNK):
                rows = np.arange(start, min(len(reads), (lane + 1) * lane_size, start + _CHUNK))
                bases, quality = _sequence(rng, templates[reads[rows]], np.zeros(len(rows), bool))
                unknown = rng.random_sample(bases.shape) < 0.0005
                bases[unknown], quality[unknown] = 4, 2
                lengths = np.where(rng.random_sample(len(rows)) < 0.002, 12, COUNT_READ_LENGTH)
                names = [b"SIM:%d:%d 1:N:0:ACGTACGT" % (lane + 1, r) for r in rows]
                _write_fastq(out, names, bases, quality, lengths)
    return len(reads)


# --- everything -----------------------------------------------------------------------------------


def parse_samples(text: str) -> list[tuple[str, int]]:
    """'DNA:3,K562:3' -> [('DNA', 3), ('K562', 3)]"""
    samples = []
    for part in text.split(","):
        cell, _, n = part.partition(":")
        if not cell or not n.isdigit() or int(n) < 1:
            raise ValueError(f"cannot read {part!r} in --samples; write CELLTYPE:REPLICATES, e.g. DNA:3,K562:3")
        samples.append((cell, int(n)))
    names = [cell for cell, _ in samples]
    if "DNA" not in names or len(names) < 2 or len({c.lower() for c in names}) < len(names):
        raise ValueError(f"--samples {text!r} must name DNA and at least one distinct cell type, each once")
    return samples


def _write_table(path: Path, header: list[str] | None, rows):
    lines = [header] if header else []
    path.write_text("".join("\t".join(map(str, row)) + "\n" for row in [*lines, *rows]))


def simulate_library(outdir, seed: int, *, library_id="SIM", reads=20_000, reads_per_barcode=6.0, read_length=150,
                     lanes=2, variants=60, satmut_positions=20, samples="DNA:3,K562:3,HepG2:3", count_depth=8.0,
                     rna_only_oligos=2) -> dict:
    """Write a library to `outdir` and return the content of its summary file."""
    outdir = Path(outdir)
    groups = parse_samples(samples)
    if (
        variants < 1
        or lanes < 1
        or not 0 <= satmut_positions <= OLIGO_LENGTH
        or read_length < 31
        or reads_per_barcode <= 0
        or count_depth < 0
        or rna_only_oligos < 0
    ):
        raise ValueError(
            "need --variants >= 1, --lanes >= 1, --satmut-positions within 0-200, "
            "--read-length >= 31, --reads-per-barcode > 0, --count-depth >= 0, --rna-only-oligos >= 0"
        )
    cells = [cell for cell, _ in groups if cell != "DNA"]
    for sub in ("", "counts", "truth"):
        (outdir / sub).mkdir(parents=True, exist_ok=True)

    def stream(k):
        return np.random.RandomState([seed, k])

    rows, sequences, activity = design_library(stream(1), variants, satmut_positions, cells)
    reference = collapse_reference(sequences)
    name_of = {seq: name for name, seq in reference.items()}
    satmut = sorted({name_of[sequences[r["ID"]]] for r in rows if r["sat_mut"] != "NA"})
    with ExitStack() as stack:
        fasta = _open_gz(stack, outdir / f"{library_id}_reference.fa.gz")
        fasta.write("".join(f">{name}\n{seq}\n" for name, seq in reference.items()).encode())
    columns = ATTRIBUTES + (SATMUT_ATTRIBUTES if satmut_positions else [])
    _write_table(outdir / f"{library_id}_attributes.tsv", columns, ([r[c] for c in columns] for r in rows))

    molecules = make_molecules(stream(2), reference, max(1, round(reads / reads_per_barcode)), satmut)
    pairs = [tuple(outdir / f"{library_id}_L{lane + 1:03}_R{mate}.fastq.gz" for mate in (1, 2)) for lane in range(lanes)]
    classes = write_match_reads(stream(3), molecules, reads, read_length, pairs)

    # A shared sequence is one physical oligo: its activity is that of the first id.
    lfc = {name_of[sequences[oligo]]: values for oligo, values in reversed(activity.items())}
    lfc["*"] = np.zeros(len(cells))
    rng = stream(4)
    abundance = rng.gamma(2.0, 0.5, len(molecules))
    present = sorted({m.oligo for m in molecules} - {"*"})
    rna_only = {present[k] for k in rng.permutation(len(present))[:rna_only_oligos]}
    replicates, count_reads = [], {}
    for cell, n in groups:
        effect = np.array([lfc[m.oligo][cells.index(cell)] if cell != "DNA" else 0.0 for m in molecules])
        absent = np.array([cell == "DNA" and m.oligo in rna_only for m in molecules])
        for r in range(1, n + 1):
            sample = f"{'plasmid' if cell == 'DNA' else cell.lower()}_r{r}"
            depth = count_depth * (0.7 + 0.6 * rng.random_sample())
            paths = [outdir / "counts" / f"{sample}_L{lane + 1:03}.fastq.gz" for lane in range(lanes)]
            count_reads[sample] = write_count_reads(rng, molecules, abundance * depth * 2.0 ** effect * ~absent,
                                                    50.0 if cell == "DNA" else 4.0, paths)
            replicates.append((sample, cell, "DNA" if cell == "DNA" else "RNA"))
    _write_table(outdir / "samples.tsv", None, replicates)

    _write_table(outdir / "truth" / "barcodes.tsv", ["barcode", "legacy_barcode", "oligo", "kind", "synthesis_errors", "reads"],
                 sorted((*m.called_barcodes(), m.oligo, m.kind, m.errors, m.reads) for m in molecules))
    _write_table(outdir / "truth" / "activity.tsv", ["ID", *cells], ([k, *v] for k, v in activity.items()))
    summary = {
        "seed": seed,
        "options": {"reads": reads, "reads_per_barcode": reads_per_barcode, "read_length": read_length, "lanes": lanes,
                    "variants": variants, "satmut_positions": satmut_positions, "samples": samples,
                    "count_depth": count_depth, "rna_only_oligos": rna_only_oligos},
        "oligo_ids": len(sequences), "reference_sequences": len(reference), "molecules": len(molecules),
        "read_classes": classes, "count_reads": count_reads, "rna_only": sorted(rna_only),
    }
    (outdir / "truth" / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    return summary


@click.command()
@click.option("--outdir", required=True, type=click.Path(file_okay=False, path_type=Path))
@click.option("--seed", required=True, type=click.IntRange(0, 2**32 - 1))
@click.option("--id", "library_id", default="SIM", show_default=True, help="Prefix of the library files.")
@click.option("--reads", default=20_000, show_default=True, help="Read pairs for matching; the number of barcodes scales with it.")
@click.option("--reads-per-barcode", default=6.0, show_default=True, help="Mean read pairs per barcode.")
@click.option("--read-length", default=150, show_default=True)
@click.option("--lanes", default=2, show_default=True, help="Files that every sample is split into.")
@click.option("--variants", default=60, show_default=True, help="Ref/alt loci; gives about five oligos each.")
@click.option("--satmut-positions", default=20, show_default=True,
              help="Mutated positions of the saturation-mutagenesis block: 200 is the whole oligo, 0 leaves it out.")
@click.option("--samples", default="DNA:3,K562:3,HepG2:3", show_default=True, help="Replicates of DNA and each cell type.")
@click.option("--count-depth", default=8.0, show_default=True, help="Mean reads per barcode in a DNA replicate.")
@click.option("--rna-only-oligos", default=2, show_default=True,
              help="Oligos without plasmid reads, for which DESeq2 does not converge.")
def simulate(outdir, seed, **options):
    """Write a synthetic library with known truth."""
    try:
        summary = simulate_library(outdir, seed, **options)
    except ValueError as error:
        raise click.UsageError(str(error)) from error
    click.echo(f"{outdir}: {summary['reference_sequences']} oligos, {summary['molecules']} molecules, "
               f"{sum(summary['read_classes'].values())} read pairs, {len(summary['count_reads'])} samples")
