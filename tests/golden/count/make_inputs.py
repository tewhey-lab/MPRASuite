"""Write the inputs of the golden data sets: `python make_inputs.py DIRECTORY`.

Each data set is a dictionary, an acc_id file and FASTQ files, small but with every case that the
counting stage treats specially. `run_legacy.sh` turns them into the expected outputs.
"""

import gzip
import random
import sys
from pathlib import Path

BASES = "ACGT"
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def sequence(rng, length):
    return "".join(rng.choices(BASES, k=length))


def dictionary_row(barcode, oligos, flag, errors, tag):
    n = len(oligos)
    each = lambda value: ",".join([value] * n)
    passed = each("0" if flag == 0 else "2")
    columns = [barcode, ",".join(oligos), each("1"), str(n), str(flag), passed, ",".join(errors)]
    return "\t".join([*columns, each("200="), each(tag), each("1:200")]) + "\n"


def dictionary(rng, tag):
    """Barcodes by kind, and the rows of a dictionary that holds all of them except the unknown."""
    oligos = [f"{chrom}:{1000 * chrom}:A:G:{allele}:wC" for chrom in range(1, 13) for allele in "RA"]
    new = lambda n: [sequence(rng, 20) for _ in range(n)]
    kinds = {
        "good": new(120),
        "collision": new(12),
        "failed": new(12),
        "unaligned": new(5),
        # flagged as failed because the rate is above 5%, but 0.050 once rounded: these are counted
        "rounded": new(4),
        "unknown": new(20),
    }
    kinds["good"][0] = "N" + kinds["good"][0][1:]
    kinds["good"][1] = "A" * 20
    kinds["good"][2] = "T" * 20
    rows = [
        dictionary_row(b, [rng.choice(oligos)], 0, [rng.choice(["0.000", "0.005", "0.050"])], tag)
        for b in kinds["good"]
    ]
    rows += [
        dictionary_row(b, rng.sample(oligos, 3), 1, ["0.000", "0.010", "0.005"], tag)
        for b in kinds["collision"]
    ]
    rows += [
        dictionary_row(b, [rng.choice(oligos)], 2, [rng.choice(["0.051", "0.400"])], tag)
        for b in kinds["failed"]
    ]
    rows += [dictionary_row(b, ["*"], 2, ["1.000"], "*") for b in kinds["unaligned"]]
    rows += [dictionary_row(b, [rng.choice(oligos)], 2, ["0.050"], tag) for b in kinds["rounded"]]
    return kinds, rows


def write_fastq(path, reads):
    with open(path, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as out:
        for i, read in enumerate(reads):
            out.write(f"@read:{i} 1:N:0:ACGT\n{read}\n+\n{'F' * len(read)}\n".encode())


def draw(rng, kinds, weights, reads):
    """Barcodes of a replicate; a few of them are far more frequent than the rest."""
    kind = rng.choices(list(weights), list(weights.values()), k=reads)
    return [rng.choice(kinds[k][: 1 + int(rng.paretovariate(0.6)) % len(kinds[k])]) for k in kind]


def complete(directory):
    """Orientation 2, MD strings, every flag in every replicate, several files per replicate."""
    rng = random.Random(1)
    kinds, rows = dictionary(rng, "200")
    # barcodes with more than one row: the last one decides
    first, second = kinds["good"][3:5]
    rows += [dictionary_row(first, ["12:12000:A:G:A:wC"], 0, ["0.010"], "200")]
    rows += [dictionary_row(second, ["1:1000:A:G:R:wC", "2:2000:A:G:R:wC"], 1, ["0.000", "0.000"], "200")]
    (directory / "dictionary.parsed").write_text("".join(rows))
    weights = {"good": 80, "collision": 6, "failed": 5, "unaligned": 2, "rounded": 3, "unknown": 8}
    sheet = []
    for replicate, celltype in [
        ("plasmid_r1", "DNA"),
        ("plasmid_r2", "DNA"),
        ("K562_r1", "K562"),
        ("K562_r2", "K562"),
        ("HepG2_r1", "HepG2"),
        ("HepG2_r2", "HepG2"),
    ]:
        for lane in (1, 2):
            barcodes = draw(rng, kinds, weights, 250)
            reads = [b + "TCTAGA" + sequence(rng, rng.randrange(6)) for b in barcodes]
            reads += [kinds["good"][5][:12], kinds["good"][6][:19], ""]  # reads that end inside the barcode
            name = f"{replicate}_L{lane}.fastq.gz"
            write_fastq(directory / name, reads)
            sheet.append(f"{name}\t{replicate}\t{celltype}\t{'DNA' if celltype == 'DNA' else 'RNA'}\n")
    (directory / "acc_id.txt").write_text("".join(sheet))


def gaps(directory):
    """Orientation 1, cs strings, replicates that lack some flags, names that R would change, and a
    sample sheet that does not start with the plasmid."""
    rng = random.Random(2)
    kinds, rows = dictionary(rng, ":200")
    (directory / "dictionary.parsed").write_text("".join(rows))
    every = {"good": 80, "collision": 6, "failed": 5, "unknown": 8}
    sheet = []
    for replicate, celltype, weights in [
        ("293T-r1", "293T", every),
        ("293T-r2", "293T", {"good": 1}),
        ("plasmid_r1", "DNA", {"good": 9, "unknown": 1}),
        ("K562_r1", "K562", {"unknown": 1}),
        ("plasmid_r2", "DNA", every),
    ]:
        barcodes = draw(rng, kinds, weights, 200)
        reads = [b.translate(COMPLEMENT)[::-1] + "AAGC" for b in barcodes]
        write_fastq(directory / f"{replicate}.fastq.gz", reads)
        sheet.append(
            f"{replicate}.fastq.gz\t{replicate}\t{celltype}\t{'DNA' if celltype == 'DNA' else 'RNA'}\n"
        )
    (directory / "acc_id.txt").write_text("".join(sheet))


if __name__ == "__main__":
    for dataset in (complete, gaps):
        target = Path(sys.argv[1]) / dataset.__name__
        target.mkdir(parents=True, exist_ok=True)
        dataset(target)
