"""A likelihood for every barcode: counts are molecules times amplification.

A sample has a small number of molecules of a barcode, and amplification makes a varying number of reads from each. For plasmid (DNA) replicate r and RNA replicate s:

    molecules in DNA replicate r   Poisson(n_r * lam_b)                        lam_b: amount of the barcode in the plasmid pool, prior G, shifted for each oligo
    molecules in RNA replicate s   Poisson(m_s * theta * lam_b * e_b)          theta: activity of the oligo; e_b: effect of the barcode, prior F
    reads of one molecule          jumps a_r(j) and b_s(j), j = 1, 2, ...      one distribution for each replicate

A share w of the barcodes is paired with the wrong oligo. Their activity is that of any oligo of the library, distribution P. All of G, F, P, w, a, b, n and m are learned from
the data (EM on a grid, no parametric shape). The likelihood of a barcode as a function of theta has lam_b, e_b and the chance of a wrong pair integrated out. That of an oligo is
the product over its barcodes, so that a single extreme barcode has a bounded weight.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.special import gammaln

from ._numba import njit, prange

H = 8  # grid points for a doubling of the rate
STEP = 2  # lam and e are on every second of them
LAM = np.arange(-8 * H, 8 * H + 1, STEP) / H  # log2, relative to the mean number of molecules in a DNA replicate
EFF = np.arange(-3 * H, 3 * H + 1, STEP) / H  # log2 of the effect of a barcode; a barcode can also be dead
SHIFT = np.arange(-3 * H, 3 * H + 1, STEP) / H  # log2 of the abundance of the barcodes of an oligo, relative to the library
THETA = np.arange(-7 * H, 11 * H + 1) / H  # log2 activity
NFFT = 8192
EXACT = 512  # counts up to here are kept as they are, larger ones in bins of 1/32 of a doubling
BINS = 32
FLOOR = 1e-13


# --- compound Poisson ---------------------------------------------------------------------------------


def bin_of(y: np.ndarray) -> np.ndarray:
    y = np.asarray(y)
    with np.errstate(divide="ignore"):
        large = EXACT + np.floor((np.log2(np.maximum(y, 1)) - np.log2(EXACT)) * BINS).astype(np.int64)
    return np.where(y < EXACT, y, np.minimum(large, EXACT + 8 * BINS - 1)).astype(np.int32)


CENTERS = np.r_[np.arange(EXACT), np.round(EXACT * 2 ** ((np.arange(8 * BINS) + 0.5) / BINS)).astype(np.int64)]


def pmf(mu: np.ndarray, jumps: np.ndarray, n: int = NFFT) -> np.ndarray:
    """P(y | mu) for y < n; one row for each mu. Only right while mu * mean(jumps) is well below n."""
    a = np.zeros(n)
    a[: min(n, len(jumps))] = jumps[:n]
    p = np.fft.irfft(np.exp(np.asarray(mu)[:, None] * (np.fft.rfft(a)[None, :] - 1)), n)
    return np.maximum(p, 0)


def log_table(mu: np.ndarray, jumps: np.ndarray) -> np.ndarray:
    """log P(y | mu) at the bins of y. Exact for small mu, a gamma distribution with the right mean and variance for large ones. A little of a broad distribution is mixed in."""
    j = np.arange(len(jumps))
    g1, g2 = (jumps * j).sum(), (jumps * j**2).sum()
    out = np.empty((len(mu), len(CENTERS)))
    small = (mu * g1 + 8 * np.sqrt(mu * g2) < NFFT / 2) & (mu < 200)
    p = pmf(mu[small], jumps)
    inside = CENTERS < NFFT
    out[np.ix_(small, inside)] = p[:, CENTERS[inside]]
    y = CENTERS.astype(float)
    for i in np.flatnonzero(~small):
        k, scale = mu[i] * g1**2 / g2, g2 / g1
        with np.errstate(divide="ignore"):
            out[i] = np.exp((k - 1) * np.log(np.maximum(y, 0.5)) - y / scale - gammaln(k) - k * np.log(scale))
    if small.any() and (~inside).any():  # far outside what small rates can give
        out[np.ix_(small, ~inside)] = 0
    broad = 1 / (y + 1) / 20
    return np.log((1 - 1e-4) * out + 1e-4 * broad + 1e-300).astype(np.float32)


def new_jumps(weight: np.ndarray, mu: np.ndarray, jumps: np.ndarray, n: int) -> tuple[np.ndarray, float]:
    """Expected number of molecules that gave j reads, for each j. `weight` is the posterior weight by rate (rows) and count (columns, below n)."""
    p = pmf(mu, jumps, 2 * n)[:, :n]
    ratio = np.where(p > FLOOR, weight / np.maximum(p, FLOOR), 0)
    f = np.conj(np.fft.rfft(p, 2 * n)) * np.fft.rfft(ratio, 2 * n)
    found = np.fft.irfft((mu[:, None] * f).sum(0), 2 * n)[:n]
    found = np.maximum(found, 0) * np.r_[jumps, np.zeros(max(0, n - len(jumps)))][:n]
    found[0] = 0
    return found, float(found.sum())


def smooth(found: np.ndarray) -> np.ndarray:
    """A distribution from expected numbers: as they are for small j, averaged over neighbours (in log j) where they are few."""
    n = len(found)
    j = np.arange(n)
    out = found.astype(float).copy()
    c = np.r_[0, np.cumsum(found)]
    for i in range(8, n):
        w = int(i * 0.06) + (1 if found[i] < 200 else 0)
        lo, hi = max(1, i - w), min(n, i + w + 1)
        out[i] = (c[hi] - c[lo]) / (hi - lo)
    out[0] = 0
    out += 1e-9 * out.sum() / (j + 1.0) ** 1.5
    out[0] = 0
    return out / out.sum()


# --- DNA ------------------------------------------------------------------------------------------------


@njit(parallel=True, cache=True)
def _dna_likelihood(tables, d):
    """P(reads of the barcode in the DNA replicates | lam_k), up to a factor for each barcode, and the log of that factor."""
    n, r = d.shape
    k = tables.shape[1]
    out = np.empty((n, k), dtype=np.float32)
    top = np.empty(n)
    for b in prange(n):
        w = np.empty(k)
        for i in range(k):
            s = 0.0
            for j in range(r):
                s += tables[j, i, d[b, j]]
            w[i] = s
        m = w.max()
        for i in range(k):
            out[b, i] = np.exp(w[i] - m)
        top[b] = m
    return out, top


@njit(parallel=True, cache=True)
def _abundance(like, kind, start, prior, seen, shifts, spread):
    """Posterior over the shift of the prior for each group of barcodes, a normal prior around 0 with this spread (in grid points), and the prior of lam that this gives for each class of barcodes."""
    n = start.shape[0] - 1
    nc, k, h = prior.shape[0], prior.shape[1], shifts.shape[0]
    moved = np.zeros((h, nc, k))
    unseen = np.empty((h, nc))
    for i in range(h):
        for c in range(nc):
            for a in range(k):
                b = min(max(a + shifts[i], 0), k - 1)
                moved[i, c, b] += prior[c, a]
            t = 0.0
            for a in range(k):
                t += moved[i, c, a] * seen[a]
            unseen[i, c] = np.log(t + 1e-300)
    out = np.zeros((n, nc, k), dtype=np.float32)
    mean = np.empty(n)
    for o in prange(n):
        ll = np.empty(h)
        for i in range(h):
            v = -0.5 * (shifts[i] / spread) ** 2
            for b in range(start[o], start[o + 1]):
                t = 0.0
                for a in range(k):
                    t += moved[i, kind[b], a] * like[b, a]
                v += np.log(t + 1e-300) - unseen[i, kind[b]]
            ll[i] = v
        m = ll.max()
        t = 0.0
        for i in range(h):
            ll[i] = np.exp(ll[i] - m)
            t += ll[i]
        mean[o] = 0.0
        for i in range(h):
            mean[o] += ll[i] / t * shifts[i]
            for c in range(nc):
                for a in range(k):
                    out[o, c, a] += ll[i] / t * moved[i, c, a]
    return out, mean


@njit(cache=True)
def _collect(q, y, rates, size):
    out = np.zeros((rates, size))
    for b in range(q.shape[0]):
        if y[b] < size:
            for i in range(rates):
                out[i, y[b]] += q[b, i]
    return out


@dataclass
class Dna:
    """How the reads of plasmid replicates come about."""

    rate: np.ndarray  # n_r
    jumps: list  # a_r
    prior: np.ndarray  # G over LAM, of all barcodes, seen or not; one row for each class of barcodes (by their reads in the dictionary)
    spread: float = 0.5  # of the abundance of oligos (log2)
    history: list = field(default_factory=list)

    def tables(self) -> np.ndarray:
        return np.stack([log_table(n * 2.0**LAM, a) for n, a in zip(self.rate, self.jumps)])

    def seen(self) -> np.ndarray:
        """Chance that a barcode has any read, by lam."""
        return np.maximum(-np.expm1(-(2.0**LAM) * self.rate.sum()), 1e-12)

    def posterior(self, dna: np.ndarray, start: np.ndarray, kind: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
        """Amount of each barcode over LAM, for barcodes sorted by oligo, and their mean abundance (log2). `kind`: the class of each barcode.
        What barcodes without a read of DNA say about the abundance is not used: they are in the data only because of their RNA."""
        table = np.atleast_2d(self.prior)
        kind = np.zeros(len(dna), np.int64) if kind is None else kind.astype(np.int64)
        d = bin_of(dna)
        some = dna.any(axis=1)
        like, _ = _dna_likelihood(self.tables(), d)
        known = np.r_[0, np.cumsum(some)][start]
        prior, mean = _abundance(like[some], kind[some], known, table, self.seen(), np.round(SHIFT * H / STEP).astype(np.int64), self.spread * H / STEP)
        q = like * prior[np.repeat(np.arange(len(start) - 1), np.diff(start)), kind]
        return (q / q.sum(axis=1, keepdims=True)).astype(np.float32), mean * STEP / H


def first_jumps(y: np.ndarray, others_empty: np.ndarray, n: int) -> np.ndarray:
    """Reads per molecule from samples that have reads of a barcode when the others have none: hardly ever more than one molecule."""
    x = y[others_empty & (y > 0) & (y < n)]
    return smooth(np.bincount(x, minlength=n))


def fit_dna(dna: np.ndarray, rounds: int = 60, sample: int = 400_000, size: int = 1024, seed: int = 1) -> Dna:
    rng = np.random.default_rng(seed)
    d = dna[dna.any(axis=1)]
    d = d[rng.permutation(len(d))[:sample]]
    d = d[(d < size).all(axis=1)]
    r = d.shape[1]
    total = d.sum(1)
    jumps = [first_jumps(d[:, j], (total - d[:, j]) <= np.quantile(total, 0.05), size) for j in range(r)]
    rate = np.array([d[:, j].mean() / (a * np.arange(size)).sum() for j, a in enumerate(jumps)])
    scale = rate.mean()  # molecules of an average barcode in a replicate: lam = 1
    rate = rate / scale * scale
    prior = np.exp(-0.5 * ((LAM - np.log2(1.0)) / 2) ** 2)
    prior /= prior.sum()
    fit = Dna(rate, jumps, prior)
    lam = 2.0**LAM
    for _ in range(rounds):
        like, top = _dna_likelihood(fit.tables(), bin_of(d))
        q = like * fit.prior
        t = q.sum(axis=1, keepdims=True)
        seen = fit.seen()
        fit.history.append(float((np.log(t[:, 0]) + top).mean() - np.log((fit.prior * seen).sum())))
        q /= t
        prior = q.mean(axis=0).astype(float) / seen  # of all barcodes, also those that are not seen
        prior[LAM < -5] = 0
        expected = (q @ (lam / seen)).sum()  # molecules per unit rate, for barcodes that are seen
        rate, jumps = [], []
        for r_ in range(r):
            w = _collect(q, d[:, r_], len(LAM), size)
            found, molecules = new_jumps(w, fit.rate[r_] * lam, fit.jumps[r_], size)
            jumps.append(smooth(found))
            rate.append(molecules / expected)
        fit.prior, fit.rate, fit.jumps = prior / prior.sum(), np.array(rate), jumps
    return fit


# --- RNA ------------------------------------------------------------------------------------------------


@njit(parallel=True, cache=True)
def _rna_step(tables, y, q, theta, effect, dead, wrong, share, step, kind):
    """One E-step. tables[s, u, y] with u = (point of theta) + step * (k + l). `wrong`: P over theta, `share`: w of each class. Returns expected numbers for F and for dead and wrong barcodes, the
    posterior over u by barcode (as numbers of the point: first those with the right oligo) and the log-likelihood."""
    n, s = y.shape
    nk, nl, nt = q.shape[1], effect.shape[0], wrong.shape[0]
    nj = nk + nl - 1
    nu = nt + step * (nj - 1)
    chunks = 128
    f, others, ll, dd = np.zeros((chunks, nl)), np.zeros((chunks, nt)), np.zeros(chunks), np.zeros(chunks)
    away, number = np.zeros((chunks, len(share))), np.zeros((chunks, len(share)))
    post = np.zeros((n, nu), dtype=np.float32)
    for c in prange(chunks):
        r, kap, lb = np.empty(nu), np.empty(nj), np.empty(nt)
        for b in range(c * n // chunks, (c + 1) * n // chunks):
            m = -1e300
            for u in range(nu):
                v = 0.0
                for i in range(s):
                    v += tables[i, u, y[b, i]]
                r[u] = v
                if v > m:
                    m = v
            for u in range(nu):
                r[u] = np.exp(r[u] - m)
            for j in range(nj):
                kap[j] = 0.0
            for k in range(nk):
                qk = q[b, k]
                if qk > 1e-7:
                    for l in range(nl):
                        kap[k + l] += qk * effect[l]
            zero = True
            for i in range(s):
                if y[b, i] > 0:
                    zero = False
            w0 = dead * np.exp(-m) if zero else 0.0
            t0 = theta[b]
            w1 = share[kind[b]]
            right = 0.0
            for j in range(nj):
                right += kap[j] * r[t0 + step * j]
            any_ = 0.0
            for t in range(nt):
                lb[t] = 0.0
                if wrong[t] > 1e-9:
                    for j in range(nj):
                        lb[t] += kap[j] * r[t + step * j]
                    any_ += wrong[t] * lb[t]
            total = (1 - w1) * right + w1 * any_ + w0
            away[c, kind[b]] += w1 * any_ / total
            number[c, kind[b]] += 1
            ll[c] += np.log(total) + m
            dd[c] += w0 / total
            for k in range(nk):
                qk = q[b, k]
                if qk > 1e-7:
                    for l in range(nl):
                        f[c, l] += (1 - w1) * qk * effect[l] * r[t0 + step * (k + l)] / total
            for j in range(nj):
                post[b, t0 + step * j] += (1 - w1) * kap[j] * r[t0 + step * j] / total
            for t in range(nt):
                if wrong[t] > 1e-9:
                    others[c, t] += w1 * wrong[t] * lb[t] / total
                    for j in range(nj):
                        post[b, t + step * j] += w1 * wrong[t] * kap[j] * r[t + step * j] / total
    return f.sum(axis=0), others.sum(axis=0), dd.sum(), post, ll.sum(), away.sum(axis=0), number.sum(axis=0)


@njit(parallel=True, cache=True)
def _collect_rna(post, y, size):
    n, nu = post.shape
    chunks = 16
    out = np.zeros((chunks, nu, size))
    for c in prange(chunks):
        for b in range(c * n // chunks, (c + 1) * n // chunks):
            if y[b] < size:
                for u in range(nu):
                    if post[b, u] > 1e-9:
                        out[c, u, y[b]] += post[b, u]
    return out.sum(axis=0)


@dataclass
class Rna:
    """How the reads of RNA replicates of one cell type come about."""

    rate: np.ndarray  # m_s
    jumps: list  # b_s
    effect: np.ndarray  # F over EFF
    dead: float  # share of barcodes that never give RNA
    wrong: np.ndarray  # P over THETA
    share: np.ndarray  # w, for each class of barcodes
    history: list = field(default_factory=list)

    @staticmethod
    def rates() -> np.ndarray:
        """log2 of all products theta * lam * e on the grid."""
        low, high = THETA[0] + LAM[0] + EFF[0], THETA[-1] + LAM[-1] + EFF[-1]
        return np.arange(round(low * H), round(high * H) + 1) / H

    def tables(self) -> np.ndarray:
        return np.stack([log_table(m * 2.0 ** self.rates(), b) for m, b in zip(self.rate, self.jumps)])


def on_grid(log2theta: np.ndarray) -> np.ndarray:
    return np.clip(np.round((log2theta - THETA[0]) * H), 0, len(THETA) - 1).astype(np.int64)


def distribution(log2theta: np.ndarray, weight: np.ndarray, width: float = 0.25) -> np.ndarray:
    """Of activities over THETA, smoothed; every second point only."""
    p = np.bincount(on_grid(log2theta), weight, len(THETA)).astype(float)
    x = np.arange(-24, 25) / H
    p = np.convolve(p, np.exp(-0.5 * (x / width) ** 2), mode="same")
    p[1::STEP] = 0
    return p / p.sum()


def fit_rna(rna: np.ndarray, posterior: np.ndarray, log2theta: np.ndarray, wrong: np.ndarray, rounds: int = 40, size: int = 4096, start: Rna | None = None, kind: np.ndarray | None = None, classes: int = 1) -> Rna:
    """`posterior`: of the DNA; `log2theta`: activity of the oligo of each barcode, as known so far; `wrong`: distribution of activities over THETA."""
    keep = (rna < size).all(axis=1)
    rna, posterior, log2theta = rna[keep], posterior[keep], log2theta[keep]
    kind = np.zeros(len(rna), np.int64) if kind is None else kind[keep].astype(np.int64)
    s = rna.shape[1]
    grid = 2.0 ** Rna.rates()
    theta = on_grid(log2theta)
    lam_mean = float((posterior @ 2.0**LAM).mean())
    if start is None:
        total = rna.sum(1)
        jumps = [first_jumps(rna[:, i], (total - rna[:, i]) == 0, size) for i in range(s)]
        rate = np.array([rna[:, i].mean() / (b * np.arange(size)).sum() / (lam_mean * np.mean(2.0**log2theta)) for i, b in enumerate(jumps)])
        effect = np.exp(-0.5 * (EFF / 0.5) ** 2) + 1e-4
        start = Rna(rate, jumps, effect / effect.sum() * 0.999, 0.001, wrong, np.full(classes, 0.02))
    fit = start
    fit.wrong = wrong
    if np.size(fit.share) != classes:
        fit.share = np.full(classes, float(np.mean(fit.share)))
    total_rate = fit.rate.sum()
    y = bin_of(rna)
    for _ in range(rounds):
        f, others, dead, post, ll, away, number = _rna_step(fit.tables(), y, posterior, theta, fit.effect, fit.dead, fit.wrong, fit.share, STEP, kind)
        fit.history.append(ll / len(rna))
        rate, jumps = [], []
        for i in range(s):
            w = _collect_rna(post, rna[:, i], size)
            some = w.any(axis=1)
            found, molecules = new_jumps(w[some], fit.rate[i] * grid[some], fit.jumps[i], size)
            jumps.append(smooth(found))
            rate.append(molecules / (w.sum(axis=1) * grid).sum())
        rate = np.array(rate)
        # the scale of F and that of the rates cannot be told apart: the sum of the rates stays
        fit.rate = rate * total_rate / rate.sum()
        right, off = f.sum(), others.sum()
        overall = off / (right + off)
        fit.jumps, fit.share, fit.dead = jumps, (away + 200 * overall) / (number + 200), dead / (right + off + dead)
        fit.effect = (f + 1e-7 * right) / (f + 1e-7 * right).sum() * (1 - fit.dead)
    return fit


@njit(cache=True)
def _shifted(prior, shift, out):
    """The prior of lam moved by `shift` grid points, which need not be a whole number."""
    k = prior.shape[0]
    i = int(np.floor(shift))
    f = shift - i
    out[:] = 0.0
    for a in range(k):
        if prior[a] > 0:
            out[min(max(a + i, 0), k - 1)] += (1 - f) * prior[a]
            out[min(max(a + i + 1, 0), k - 1)] += f * prior[a]


@njit(cache=True)
def _dna_only(like, kind, first, last, prior, seen, shift, spread, moved, any_):
    """log of P(DNA reads | abundance) * P(abundance) for one oligo, given that its barcodes have DNA reads."""
    for c in range(prior.shape[0]):
        _shifted(prior[c], shift, moved[c])
        t = 0.0
        for a in range(moved.shape[1]):
            t += moved[c, a] * seen[a]
        any_[c] = np.log(t + 1e-300)
    v = -0.5 * (shift / spread) ** 2
    for b in range(first, last):
        t = 0.0
        for a in range(moved.shape[1]):
            t += moved[kind[b], a] * like[b, a]
        v += np.log(t + 1e-300) - any_[kind[b]]
    return v


@njit(parallel=True, cache=True)
def _range(like, kind, start, prior, seen, spread, reach):
    """Most likely abundance of the barcodes of each oligo and its error (both in grid points), from the DNA alone."""
    n = start.shape[0] - 1
    top, error = np.zeros(n), np.empty(n)
    for o in prange(n):
        moved, any_ = np.empty(prior.shape), np.empty(prior.shape[0])
        if start[o + 1] == start[o]:
            error[o] = spread
            continue
        best = -1e300
        for i in range(-reach, reach + 1):
            v = _dna_only(like, kind, start[o], start[o + 1], prior, seen, float(i), spread, moved, any_)
            if v > best:
                best, top[o] = v, i
        h = 1.0
        for _ in range(6):  # a parabola through three points, which come closer until they are about one error apart
            l = _dna_only(like, kind, start[o], start[o + 1], prior, seen, top[o] - h, spread, moved, any_)
            m = _dna_only(like, kind, start[o], start[o + 1], prior, seen, top[o], spread, moved, any_)
            r = _dna_only(like, kind, start[o], start[o + 1], prior, seen, top[o] + h, spread, moved, any_)
            bend = l - 2 * m + r
            if bend >= -1e-9:
                error[o] = spread
                break
            top[o] += min(max(0.5 * (l - r) / bend, -1.0), 1.0) * h
            error[o] = min(np.sqrt(-1 / bend) * h, spread)
            if h <= 1.5 * error[o]:
                break
            h = max(error[o], h / 4)
    return top, error


@njit(parallel=True, cache=True)
def _within_step(like, kind, start, prior, seen, top, error, spread, points, width):
    """One EM step for the distribution of lam among the barcodes of one oligo and class, relative to the abundance of the oligo, and for the spread of the abundances. Returns expected numbers
    by class over LAM (also of the barcodes that are not seen), the sum of squares of the abundances (grid points), and the log-likelihood."""
    n, nc, k = start.shape[0] - 1, prior.shape[0], prior.shape[1]
    chunks = 64
    found, square, logs = np.zeros((chunks, nc, k)), np.zeros(chunks), np.zeros(chunks)
    for g in prange(chunks):
        moved, x, ll, part = np.empty((points, nc, k)), np.empty(points), np.empty(points), np.empty((points, nc, k))
        number = np.empty(nc)
        for o in range(g * n // chunks, (g + 1) * n // chunks):
            first, last = start[o], start[o + 1]
            if last == first:
                continue
            number[:] = 0.0
            for b in range(first, last):
                number[kind[b]] += 1
            part[:] = 0.0
            for j in range(points):
                x[j] = top[o] + error[o] * width * (2 * j / (points - 1) - 1)
                i = int(np.floor(x[j]))
                f = x[j] - i
                ll[j] = -0.5 * (x[j] / spread) ** 2 - np.log(spread)
                for c in range(nc):
                    if number[c] == 0:
                        continue
                    _shifted(prior[c], x[j], moved[j, c])
                    p = 1e-300
                    for a in range(k):
                        p += moved[j, c, a] * seen[a]
                    ll[j] -= number[c] * np.log(p)
                    for a in range(k):
                        u, v = min(max(a + i, 0), k - 1), min(max(a + i + 1, 0), k - 1)
                        part[j, c, a] += number[c] / p * prior[c, a] * ((1 - f) * (1 - seen[u]) + f * (1 - seen[v]))
                for b in range(first, last):
                    c = kind[b]
                    t = 1e-300
                    for a in range(k):
                        t += moved[j, c, a] * like[b, a]
                    ll[j] += np.log(t)
                    for a in range(k):
                        if prior[c, a] > 0:
                            u, v = min(max(a + i, 0), k - 1), min(max(a + i + 1, 0), k - 1)
                            part[j, c, a] += prior[c, a] * ((1 - f) * like[b, u] + f * like[b, v]) / t
            m = ll.max()
            t = 0.0
            for j in range(points):
                ll[j] = np.exp(ll[j] - m)
                t += ll[j]
            logs[g] += m + np.log(t * error[o])
            for j in range(points):
                square[g] += ll[j] / t * x[j] ** 2
                for c in range(nc):
                    for a in range(k):
                        found[g, c, a] += ll[j] / t * part[j, c, a]
    return found.sum(axis=0), square.sum(), logs.sum()


def fit_within(fit: Dna, dna: np.ndarray, oligo: np.ndarray, rounds: int = 60, sample: int = 500_000, points: int = 13, width: float = 3.0, seed: int = 1, kind: np.ndarray | None = None, classes: int = 1) -> Dna:
    """Separates the prior of `fit`, which is that of all barcodes, into the distribution among the barcodes of an oligo, for each class of barcodes, and the spread of the oligos (`oligo` need not
    be sorted)."""
    kind = np.zeros(len(dna), np.int64) if kind is None else kind.astype(np.int64)
    rng = np.random.default_rng(seed)
    some = dna.any(axis=1)
    number = np.bincount(oligo[some])
    order = rng.permutation(np.flatnonzero(number >= 10))
    chosen = np.zeros(len(number), bool)
    chosen[order[np.cumsum(number[order]) <= sample]] = True
    keep = np.flatnonzero(some & chosen[np.minimum(oligo, len(number) - 1)])
    keep = keep[np.argsort(oligo[keep], kind="stable")]
    label = np.unique(oligo[keep], return_inverse=True)[1]
    start = starts(label, label.max() + 1)
    like, _ = _dna_likelihood(fit.tables(), bin_of(dna[keep]))
    kind = kind[keep]
    prior, spread, seen, history = np.tile(np.atleast_2d(fit.prior)[:1], (classes, 1)), fit.spread * H / STEP, fit.seen(), []
    for i in range(rounds):
        if i % 5 == 0:
            top, error = _range(like, kind, start, prior, seen, spread, round(3 * H / STEP))
        found, square, logs = _within_step(like, kind, start, prior, seen, top, error, spread, points, width)
        found[:, LAM < -6] = 0
        found += 1e-3 * found.sum(axis=0) / found.sum() * 100  # a class with hardly any barcodes has the prior of all
        prior, spread = found / found.sum(axis=1, keepdims=True), float(np.sqrt(square / (len(start) - 1)))
        history.append(logs / len(keep))
    return Dna(fit.rate, fit.jumps, prior, spread * STEP / H, history)


@njit(parallel=True, cache=True, fastmath=True)
def _joint(tables, y, like, kind, start, prior, no_dna, no_rna, top, error, spread, points, width, effect, dead, wrong, share, step, out):
    """Fills `out` with the log-likelihood of each oligo over the abundance of its barcodes and theta, up to a constant for each oligo. `tables`: log P(count) by replicate, count and rate; `like`: of the DNA reads of a barcode
    over lam; `top`, `error`: where the abundance is; `effect`: on every point of the grid of theta, while lam is on every second one. The logarithm is taken of products over 16 barcodes, which is much faster than one for each."""
    n, nt, s = start.shape[0] - 1, wrong.shape[0], y.shape[1]
    nc, nk, nl = prior.shape[0], prior.shape[1], effect.shape[0]
    nv = nt + step * (nk - 1)
    nu = nv + nl - 1
    # chance of no RNA over theta and lam, with the effect of the barcode averaged out
    none = np.zeros(nv)
    for v in range(nv):
        for l in range(nl):
            none[v] += effect[l] * no_rna[v + l]
        none[v] += dead
    for o in prange(n):
        moved = np.empty((points, nc, nk))
        members = np.zeros(nc)
        weight = np.empty(points)
        total = np.zeros((points, nt))
        product = np.ones((points, nt))
        for j in range(points):
            x = top[o] + error[o] * width * (2 * j / (points - 1) - 1)
            for c in range(nc):
                _shifted(prior[c], x, moved[j, c])
            weight[j] = 0.0
        r, h, f = np.empty(nu), np.empty(nv), np.empty(nt)
        w = np.empty(nk)
        number = start[o + 1] - start[o]
        for place in range(number):
            b = start[o] + place
            kb = kind[b]
            members[kb] += 1
            w1 = share[kb]
            zero = True
            r[:] = 0.0
            for i in range(s):
                if y[b, i] > 0:
                    zero = False
                row = tables[i, y[b, i]]
                for u in range(nu):
                    r[u] += row[u]
            m = -1e300
            for u in range(nu):
                m = max(m, r[u])
            for u in range(nu):
                r[u] = np.exp(r[u] - m)
            h[:] = 0.0
            for l in range(nl):
                e = effect[l]
                if e > 0:
                    part = r[l : l + nv]
                    for v in range(nv):
                        h[v] += e * part[v]
            w0 = dead * np.exp(-m) if zero else 0.0
            for j in range(points):
                most = 0.0
                for k in range(nk):
                    w[k] = moved[j, kb, k] * like[b, k]
                    most = max(most, w[k])
                f[:] = 0.0
                all_ = 0.0
                for k in range(nk):
                    if w[k] > 1e-7 * most:
                        all_ += w[k]
                        wk, part = w[k], h[step * k : step * k + nt]
                        for t_ in range(nt):
                            f[t_] += wk * part[t_]
                mean, peak_ = 0.0, 0.0
                for t_ in range(nt):
                    mean += wrong[t_] * f[t_]
                    peak_ = max(peak_, f[t_])
                rest = w1 * mean + w0 * all_
                scale = 1 / ((1 - w1) * peak_ + rest + 1e-300)
                weight[j] -= np.log(scale)
                line = product[j]
                for t_ in range(nt):
                    line[t_] *= ((1 - w1) * f[t_] + rest) * scale
            if place % 16 == 15 or place == number - 1:
                for j in range(points):
                    for t_ in range(nt):
                        total[j, t_] += np.log(product[j, t_])
                        product[j, t_] = 1.0
        for j in range(points):  # given that a barcode has any read
            for t_ in range(nt):
                total[j, t_] += weight[j]
            for c in range(nc):
                if members[c] == 0:
                    continue
                mean = 0.0
                for t_ in range(nt):
                    v = 0.0
                    for k in range(nk):
                        v += moved[j, c, k] * no_dna[k] * none[t_ + step * k]
                    f[t_] = v
                    mean += wrong[t_] * v
                for t_ in range(nt):
                    total[j, t_] -= members[c] * np.log(max(1 - (1 - share[c]) * f[t_] - share[c] * mean, 1e-12))
        m = -1e300
        for j in range(points):
            for t_ in range(nt):
                m = max(m, total[j, t_])
        for j in range(points):
            for t_ in range(nt):
                out[o, j, t_] = total[j, t_] - m


def on_every_point(effect: np.ndarray) -> np.ndarray:
    """The distribution of the effect of a barcode, which is learned on every second point of the grid, between them too. A barcode with a hundred RNA molecules tells its rate to a tenth of a
    doubling. With an effect on every second point only, its likelihood would jump from one point of theta to the next, and say more about theta than it knows."""
    fine = np.interp(np.arange(STEP * (len(effect) - 1) + 1), STEP * np.arange(len(effect)), effect)
    return fine * effect.sum() / fine.sum()


def starts(oligo: np.ndarray, n: int) -> np.ndarray:
    return np.r_[0, np.cumsum(np.bincount(oligo, minlength=n))]


def curves(dna_fit: Dna, rna_fit: Rna, dna: np.ndarray, rna: np.ndarray, oligo: np.ndarray, n: int, points: int = 17, width: float = 3.0, kind: np.ndarray | None = None) -> np.ndarray:
    """log-likelihood over THETA of every oligo; `oligo` is sorted. Barcodes without any read are left out, and the likelihood is that of the others given that they have reads. How abundant the
    barcodes of the oligo are in the plasmid pool is integrated out, over `points` values within `width` errors of what the DNA says."""
    from . import pairs  # late, because pairs imports this module

    table, x, _, _, some = pairs.tables(dna_fit, rna_fit, dna, rna, oligo, n, points=points, width=width, kind=kind)
    out = pairs.single(table, x, dna_fit.spread)
    out[~some] = 0
    return out


def peak(curve: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Position (log2), standard error and height of the maximum of each row, by a parabola through the three points around it."""
    i = np.clip(curve.argmax(axis=1), 1, curve.shape[1] - 2)
    row = np.arange(len(curve))
    a, b, c = (curve[row, i + k] for k in (-1, 0, 1))
    bend = a - 2 * b + c
    with np.errstate(divide="ignore", invalid="ignore"):
        shift = np.where(bend < 0, 0.5 * (a - c) / bend, 0)
        se = np.where(bend < 0, np.sqrt(-1 / bend) / H, np.nan)
        top = b - 0.25 * (a - c) * shift
    return THETA[i] + np.clip(shift, -1, 1) / H, se, top
