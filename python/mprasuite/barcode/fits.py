"""Learning the noise of the library and of the experiment, and keeping it between runs.

Nothing here has an assumed shape: the amounts, the reads per molecule, the effect of a barcode, the share
of barcodes on the wrong oligo and the spread of the abundances are all distributions on grids, learned by
EM from the dataset itself. The plasmid parts are a property of the library, so they are learned once and
reused for every cell type of it; the RNA parts are learned once per cell type, because amplification,
transfection and depth differ.

This is the expensive half of the model, so the fitted objects are cached. They are stored as plain `.npz`
rather than pickled, so that a cache written by one version cannot execute code when another reads it.

Transcribed from `methods/run_molecules.py` of the validated prototype, with one deliberate difference: the
prototype warm-started the RNA fit from an earlier one if it found a file, to save time between experiments.
Here the RNA fit always starts cold and runs its three rounds, because a result that depends on which files
happen to be lying about is not reproducible. The plasmid fits, which do not warm-start, are unchanged.

**The cache may never change an answer.** It is a memo of a deterministic computation and nothing else: a
run that finds a cache must give what the same run with an empty one gives, byte for byte. Everything that
could break that is held to it here:

* Every fit is seeded (`fit_dna` and `fit_within` take `seed=1`; the sample of oligos for the RNA fit draws
  from `default_rng(3)`), so the same input gives the same fit on any machine and at any thread count.
* The plasmid fits are named for the library and reused across its cell types, which is only sound because
  the arrays they are fitted to do not depend on the cell type: `inputs.build` keeps every barcode that was
  seen in *any* sample, so `Dataset.dna` and `dna_size` are the same whichever cell type is being built.
  If that filter is ever narrowed to the cell type in hand, these two fits stop being a property of the
  library and this cache becomes order-dependent -- then they must be keyed by cell type as well.
* The number of barcode classes is part of the key and is checked when a file is read, because `prior` and
  `share` have a row per class and the kernels index them inside `@njit` with no bounds check. Before that,
  a run without `--dictionary` (one class) followed by one with (ten) under the same `--fit-cache` read
  past the end of an array.

What the cache is *not* is a way to carry work between runs of the pipeline: `BARCODE_MODEL` points it at
a directory inside the Nextflow task's own work directory, which is made fresh for the task and thrown
away after it, so a pipeline run never sees a cache that another run wrote.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from . import molecules as m
from .calibrate import center
from .inputs import Dataset, classes

DNA_FIT, WITHIN_FIT, RNA_FIT = "dna", "within", "rna"
ENOUGH = 30  # barcodes an oligo needs before it can tell the RNA fit anything


def _save(path: Path, obj, kinds: int) -> None:
    """A Dna or Rna as arrays. `jumps` is ragged, so each replicate is stored on its own."""
    fields = {k: v for k, v in vars(obj).items() if k not in ("jumps", "history")}
    jumps = {f"jumps_{i}": np.asarray(a) for i, a in enumerate(obj.jumps)}
    partial = path.with_suffix(".partial.npz")
    np.savez_compressed(partial, _kind=np.array(type(obj).__name__), _classes=np.array(kinds), **jumps,
                        **{k: np.asarray(v) for k, v in fields.items()})
    partial.replace(path)


def _load(path: Path, kinds: int):
    """The object `_save` wrote. Only the two classes of this module are built.

    A file fitted with a different number of barcode classes is refused rather than read: `prior` and
    `share` have a row for each class and the kernels index them with no bounds check, so reading one
    would be an out-of-bounds read inside `@njit`, not an error. The names also carry the count, so this
    catches a file that was copied or renamed rather than one the same cache directory holds.
    """
    with np.load(path, allow_pickle=False) as data:
        name = str(data["_kind"])
        cls = {"Dna": m.Dna, "Rna": m.Rna}[name]
        written = int(data["_classes"]) if "_classes" in data.files else -1
        if written != kinds:
            had = f"{written} classes of barcode" if written > 0 else "an unrecorded number of classes"
            raise ValueError(
                f"{path} was fitted with {had} and this run has {kinds}. The number of classes changes with "
                "--dictionary, so a cache made with one cannot be used without it, or the other way about. "
                "Give --fit-cache a directory of its own for this run, or pass --refit to learn the noise again."
            )
        jumps = [data[f"jumps_{i}"] for i in range(len(data.files)) if f"jumps_{i}" in data]
        skip = ("_kind", "_classes")
        fields = {k: data[k] for k in data.files if k not in skip and not k.startswith("jumps_")}
        for scalar in ("spread", "dead"):
            if scalar in fields:
                fields[scalar] = float(fields[scalar])
        return cls(jumps=jumps, **fields)


def _for_replicates(path: Path, obj, replicates: int, what: str):
    """A fit holds one rate and one jump distribution for each replicate, and the kernels index them by
    replicate with no bounds check. The cache name cannot carry this: the same library and cell type can be
    run with a different condition file, or with some replicates left out, under the same `--fit-cache`.
    """
    had = len(np.atleast_1d(obj.rate))
    if had != replicates:
        raise ValueError(
            f"{path} was fitted to {had} {what} replicates and this run has {replicates}. A cached fit is "
            "tied to the replicates it was made from. Give --fit-cache a directory of its own for this run, "
            "or pass --refit to learn the noise again."
        )
    return obj


def ratio_of_sums(data: Dataset) -> np.ndarray:
    """The starting activities: log2 of summed RNA over summed plasmid, both depth-corrected."""
    dna = np.bincount(data.oligo, (data.dna / data.dna_size).mean(1), data.n)
    rna = np.bincount(data.oligo, (data.rna / data.rna_size).mean(1), data.n)
    with np.errstate(all="ignore"):
        return np.log2(rna / dna)


def fit(
    data: Dataset,
    cache: Path | None = None,
    name: str = "dataset",
    library: str = "library",
    sample: int = 500_000,
    refit: bool = False,
    log=print,
) -> tuple[m.Dna, m.Rna]:
    """The plasmid and RNA noise of this dataset, learned or taken from the cache.

    The activities the RNA fit needs are first ratios of sums and then the model's own, which is why it
    runs three times when there is nothing cached to start from.
    """
    # Checked before anything is fitted: too few barcodes an oligo and the EM runs out of data somewhere
    # deep inside, with a message about an empty array that says nothing about the cause.
    per_oligo = np.bincount(data.oligo, minlength=data.n)
    if not (per_oligo >= ENOUGH).any():
        raise ValueError(
            f"the largest oligo has {int(per_oligo.max())} barcodes. The barcode model learns the noise of "
            f"the experiment from oligos with at least {ENOUGH} barcodes, so it cannot run on this library. "
            "`mprasuite model` has no such requirement"
        )
    if cache is not None:
        cache.mkdir(parents=True, exist_ok=True)
    kind_count = classes(data.kind)
    # The number of barcode classes is part of the name, so a run with a dictionary and one without never
    # look at each other's files; `_load` checks it again, for a file that was copied under another name.
    # `prior` and `share` have a row for each class and the kernels index them inside @njit with no bounds
    # check, so reading the wrong one is an out-of-bounds read rather than an error.
    paths = {
        kind: None if cache is None else cache / f"{stem}.k{kind_count}.{kind}.npz"
        for kind, stem in ((DNA_FIT, library), (WITHIN_FIT, library), (RNA_FIT, name))
    }

    dna_path = paths[DNA_FIT]
    if dna_path is not None and dna_path.exists() and not refit:
        dna = _for_replicates(dna_path, _load(dna_path, kind_count), data.dna.shape[1], "plasmid")
        log(f"plasmid noise of {library} from the cache")
    else:
        dna = m.fit_dna(data.dna, rounds=60, sample=sample)
        reads = [round(float((a * np.arange(len(a))).sum()), 2) for a in dna.jumps]
        log(f"plasmid: {np.round(dna.rate, 3)} molecules, {reads} reads per molecule")
        if dna_path is not None:
            _save(dna_path, dna, kind_count)

    within_path = paths[WITHIN_FIT]
    if within_path is not None and within_path.exists() and not refit:
        dna = _for_replicates(within_path, _load(within_path, kind_count), data.dna.shape[1], "plasmid")
        log(f"abundances of {library} from the cache")
    else:
        dna = m.fit_within(dna, data.dna, data.oligo, rounds=40, sample=sample, kind=data.kind, classes=kind_count)
        mean = dna.prior @ m.LAM
        log(
            f"spread of the abundance between oligos {dna.spread:.3f}; of the barcodes of one oligo, "
            f"by class: mean (log2) {np.round(mean, 2)}, sd {np.round(np.sqrt(dna.prior @ m.LAM**2 - mean**2), 2)}"
        )
        if within_path is not None:
            _save(within_path, dna, kind_count)

    rna_path = paths[RNA_FIT]
    rna = _load(rna_path, kind_count) if rna_path is not None and rna_path.exists() and not refit else None
    if rna is not None:
        _for_replicates(rna_path, rna, data.rna.shape[1], "RNA")
        log(f"RNA noise of {name} from the cache")
        return dna, rna

    kind = np.zeros(len(data.oligo), np.int64) if data.kind is None else data.kind
    seen = data.dna.any(1)
    d, y, o, kd = data.dna[seen], data.rna[seen], data.oligo[seen], kind[seen]
    counted = np.bincount(o, minlength=data.n)
    activity = ratio_of_sums(data)
    activity = activity - center(activity)
    for _ in range(3):
        if rna is not None:
            curves = m.curves(dna, rna, data.dna, data.rna, data.oligo, data.n, points=7, width=2.0, kind=kind)
            activity = np.where(curves.any(1), m.peak(curves)[0], np.nan)
            activity = activity - center(activity)
        ok = np.flatnonzero((counted >= ENOUGH) & np.isfinite(activity))
        if not len(ok):
            raise ValueError(
                "no oligo has 30 barcodes with a plasmid read and a finite activity, so the noise of the "
                "experiment cannot be learned. The barcode model needs a library of many barcodes per oligo"
            )
        level = np.clip(np.floor(activity[ok]), -1, 5)
        rng = np.random.default_rng(3)
        # as many barcodes from active as from inactive oligos: the rare wrong pairs show there
        each = max(1, int(sample / 7 / np.median(counted[ok])))
        some = np.concatenate([rng.permutation(ok[level == value])[:each] for value in np.unique(level)])
        pick = np.isin(o, some)
        start = m.starts(np.unique(o[pick], return_inverse=True)[1], len(some))
        posterior = dna.posterior(d[pick], start, kd[pick])[0]
        wrong = m.distribution(activity[ok], counted[ok].astype(float))
        rna = m.fit_rna(y[pick], posterior, activity[o[pick]], wrong, rounds=15, start=rna, kind=kd[pick], classes=kind_count)
        reads = [round(float((a * np.arange(len(a))).sum()), 2) for a in rna.jumps]
        log(
            f"RNA: {np.round(rna.rate, 3)} molecules, {reads} reads per molecule; dead {rna.dead:.4f}, "
            f"wrong {np.round(rna.share, 3)}, barcodes {int(pick.sum())}, "
            f"log L {rna.history[0]:.4f} to {rna.history[-1]:.4f}"
        )
    if rna_path is not None:
        _save(rna_path, rna, kind_count)
    return dna, rna
