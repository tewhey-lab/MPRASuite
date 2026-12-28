#!/usr/bin/env python3
"""Fetch the ENCODE files listed in manifest.tsv, with resume and md5 verification.

Usage:
    fetch.py --dest DIR [--tier model,ref] [--library OL26] [--accession ENCFF...] [--jobs 8]
    fetch.py --dest DIR --index 12          # one manifest row (for a SLURM array)

Files are written as DIR/<library>/<accession>.<ext>. A file is only given its final name
after its md5 matches the manifest, so an interrupted download can never be mistaken for a
complete one. All files are public; no credentials are used.
"""
import argparse
import csv
import hashlib
import os
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
CHUNK = 64 << 20


def read_manifest(path=HERE / "manifest.tsv"):
    with open(path) as fh:
        header = fh.readline().lstrip("#").rstrip("\n").split("\t")
        return [dict(zip(header, r)) for r in csv.reader(fh, delimiter="\t")]


def https_url(s3_uri):
    bucket, key = s3_uri[len("s3://"):].split("/", 1)
    return f"https://{bucket}.s3.amazonaws.com/{key}"


def md5sum(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        while block := fh.read(8 << 20):
            h.update(block)
    return h.hexdigest()


def _range(url, fd, start, end, tries=6):
    for attempt in range(tries):
        try:
            req = urllib.request.Request(url, headers={"Range": f"bytes={start}-{end}"})
            with urllib.request.urlopen(req, timeout=120) as resp:
                pos = start
                while block := resp.read(4 << 20):
                    os.pwrite(fd, block, pos)
                    pos += len(block)
            if pos != end + 1:
                raise OSError(f"short read: got {pos - start} of {end + 1 - start}")
            return
        except Exception as exc:  # retry every transient network failure
            if attempt == tries - 1:
                raise
            print(f"  retry {attempt + 1} for bytes {start}-{end}: {exc}", file=sys.stderr)
            time.sleep(2 ** attempt)


def download(url, out, size, md5, streams=8):
    """`out` only gets its name after its md5 is right"""
    if out.exists() and out.stat().st_size == size:
        return "present"
    out.parent.mkdir(parents=True, exist_ok=True)
    part = out.with_suffix(out.suffix + ".part")
    t0 = time.time()
    fd = os.open(part, os.O_RDWR | os.O_CREAT, 0o644)
    try:
        os.ftruncate(fd, size)
        spans = [(s, min(s + CHUNK, size) - 1) for s in range(0, size, CHUNK)]
        with ThreadPoolExecutor(streams) as pool:
            list(pool.map(lambda se: _range(url, fd, *se), spans))
    finally:
        os.close(fd)
    got = md5sum(part)
    if got != md5:
        part.unlink()
        raise OSError(f"{out.name}: md5 {got} is not {md5}")
    part.rename(out)
    rate = size / 1e6 / max(time.time() - t0, 1e-3)
    return f"downloaded {size / 1e9:.2f} GB at {rate:.0f} MB/s, md5 ok"


def fetch(row, dest, streams):
    out = Path(dest) / row["library"] / f"{row['accession']}.{row['ext']}"
    return out, download(https_url(row["s3_uri"]), out, int(row["size"]), row["md5"], streams)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dest", required=True)
    ap.add_argument("--tier")
    ap.add_argument("--library")
    ap.add_argument("--accession")
    ap.add_argument("--index", type=int, help="0-based manifest row")
    ap.add_argument("--jobs", type=int, default=8, help="parallel range requests per file")
    ap.add_argument("--list", action="store_true")
    a = ap.parse_args()
    rows = read_manifest()
    if a.index is not None:
        rows = [rows[a.index]]
    for key in ("tier", "library", "accession"):
        want = getattr(a, key)
        if want:
            rows = [r for r in rows if r[key] in want.split(",")]
    if a.list:
        for r in rows:
            print("\t".join(r.values()))
        return 0
    failed = 0
    for r in rows:
        try:
            path, note = fetch(r, a.dest, a.jobs)
            print(f"OK {r['accession']} {path} ({note})", flush=True)
        except (OSError, ValueError) as exc:  # report it and go on with the other files
            failed += 1
            print(f"FAILED {r['accession']}: {exc}", file=sys.stderr, flush=True)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
