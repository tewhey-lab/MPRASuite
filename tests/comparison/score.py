"""How well a method did: on a library with a known answer, on a real one with several windows for each variant, and by the probability that genetics
gives each variant of being causal."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.sparse import csr_array
from scipy.stats import false_discovery_control

LEVELS = (0.1, 0.01)  # false discovery rates
RANKED = 0.05  # share of false calls at which the lists of all methods are cut, to compare their order
HIGH_PIP, LOW_PIP = (0.1, 0.5, 0.9), 0.01  # from each of the first, and below the second
RESAMPLED = 1000


def score(result: pd.DataFrame, truth: pd.Series, fold: float = 0.0) -> dict:
    """`result` has the columns estimate, pvalue and perhaps se, by the IDs of `truth`. With the columns pvalue_holdout and se_holdout, only results are
    called that have the same FDR by the hold-out, too. What is said about p-values and intervals is then about those of the hold-out.

    A call is false if there is no effect, or if it has the other direction.

    `fold` is the smallest |estimate| the method requires of a call as well as the FDR, so that `calls`, `false_calls` and
    `found` describe the method as it is shipped rather than its test alone. It is deliberately kept out of the other four
    measures, which are not about calling: `p_below_0.05_without_effect` asks whether the test itself is honest, and gating
    it on effect size would make the 5% it is compared against meaningless; `found_with_5%_false` is about the order of a
    list, not a threshold; and the slope, the typical error and the interval are about estimation."""
    true = truth.reindex(result.index)
    known = true.notna() & np.isfinite(result["estimate"]) & result["pvalue"].notna()
    result, true = result[known], true[known]
    estimate, p = result["estimate"], result["pvalue"]
    fdr, nothing, right = _fdr(result), true == 0, np.sign(estimate) == np.sign(true)
    effects = sorted(set(true.abs()) - {0})
    held_out = "pvalue_holdout" in result
    judged, se = (result["pvalue_holdout"], result["se_holdout"]) if held_out else (p, result.get("se", pd.Series(np.nan, p.index)))
    def called(level: float) -> pd.Series:
        passed = fdr <= level
        return passed & (estimate.abs() >= fold) if fold > 0 else passed

    out = {
        "tested": len(p),
        "p_below_0.05_without_effect": _share(judged[nothing & judged.notna()] < 0.05),
        "calls": {str(level): int(called(level).sum()) for level in LEVELS},
        "false_calls": {str(level): _share(~right[called(level)]) for level in LEVELS},
        "found": {str(size): _share((called(LEVELS[0]) & right)[true.abs() == size]) for size in effects},
        "found_with_5%_false": _found_in_order(_order(result), right.to_numpy(), nothing.to_numpy()),
        # a regression on the truth, which has no error
        "slope": round(float(np.polyfit(true, estimate, 1)[0]), 4) if effects else None,
        "median_without_effect": round(float(estimate[nothing].median()), 4),
        "typical_error": round(float((estimate - true).abs().median()), 4),
    }
    if se.notna().any():
        out["95%_interval_holds"] = _share(((estimate - true).abs() <= 1.96 * se)[se.notna()])
    return out


def _fdr(result: pd.DataFrame) -> pd.Series:
    """Of Benjamini and Hochberg over all tests; with a hold-out, the larger one of the two, and 1 where nothing is known about it."""
    fdr = [pd.Series(false_discovery_control(p.clip(0, 1)), result.index) for p in _pvalues(result)]
    return fdr[0].combine(fdr[-1], max)


def _order(result: pd.DataFrame) -> np.ndarray:
    """What the results are sorted by: the p-value, or the larger one of the two."""
    p = _pvalues(result)
    return np.maximum(p[0], p[-1]).to_numpy()


def _pvalues(result: pd.DataFrame) -> list[pd.Series]:
    return [result["pvalue"], *([result["pvalue_holdout"].fillna(1)] if "pvalue_holdout" in result else [])]


def repeats(results: dict[str, pd.DataFrame], variant: pd.Series, like: str) -> dict | None:
    """Do called skews have the same direction in the other windows of their variant? Every window has oligos of its own, and so other barcodes: what
    comes from barcodes does not repeat. `variant` says which IDs are windows of one variant. The direction in the others is that of the mean over all
    methods. Also for lists that are as long as that of the method `like`."""
    tables = {what: pd.DataFrame({method: result[what] for method, result in results.items()}) for what in ("estimate", "pvalue")}
    tested = tables["estimate"].notna().all(axis=1) & tables["pvalue"].notna().all(axis=1)
    estimate = tables["estimate"][tested]
    results = {method: result.reindex(estimate.index) for method, result in results.items()}
    mean, variant = estimate.mean(axis=1), variant.reindex(estimate.index)
    number = mean.groupby(variant).transform("size")
    others = ((mean.groupby(variant).transform("sum") - mean) / (number - 1))[number > 1]
    if others.empty:
        return None
    called = pd.DataFrame({method: _fdr(result) for method, result in results.items()}).loc[others.index] <= LEVELS[0]
    same = estimate.loc[others.index].apply(np.sign).eq(np.sign(others), axis=0)
    first = int(called[like].sum())
    ranks = pd.DataFrame({method: _order(result) for method, result in results.items()}, estimate.index).loc[others.index].rank(method="first")
    never = ~called.any(axis=1)
    return {
        "tests": len(others), "same direction if nobody calls it": _share(same.iloc[:, 0][never]), "equal lists": {"like": like, "length": first},
        "methods": {method: {"calls": int(called[method].sum()), "same direction": _share(same[method][called[method]]),
                             "same direction in equal lists": _share(same[method][ranks[method] <= first])} for method in results},
    }  # fmt: skip


def enrichment(called: pd.DataFrame, variant: pd.Series, pip: pd.Series, strata: pd.Series, like: str, high_pip: tuple[float, ...] = HIGH_PIP, seed: int = 1) -> dict:
    """How much more often a method calls variants with a high PIP (posterior inclusion probability of a fine-mapped association) than those with a low one.
    Causal variants are among the former.

    One row for each test, that is, for each window and cell type of a variant; one column for each method. A variant counts once, however many tests it has. Causal
    variants are more often in active elements, and there a method calls more, right or wrong. So the ratio is also given as "matched": tests with a low PIP get the weights that
    those with a high one have in the same of the `strata`, for example of about the same activity. The interval covers 95% of what comes out if the variants, with all their
    tests, are drawn again at random. `to like` is the ratio relative to that of the method `like` in the same samples: the methods have most calls in common, so
    that this is much better known than the two ratios."""
    pip = variant.map(pip).to_numpy(dtype=float)
    out = {}
    for level in high_pip:
        used = (pip >= level) | (pip < LOW_PIP)
        high = pip[used] >= level
        if not high.any() or high.all():
            continue
        place, names = pd.factorize(variant[used])
        stratum = pd.factorize(strata[used], use_na_sentinel=False)[0]  # tests without an activity are a group of their own
        times, weight = _drawn_again(len(names), seed).T, 1 / np.bincount(place)[place]

        def by_stratum(chosen: np.ndarray, place=place, stratum=stratum, times=times, weight=weight) -> np.ndarray:
            """Tests in each stratum and sample; those of a variant add up to 1."""
            return csr_array((weight * chosen, (stratum, place)), shape=(stratum.max() + 1, len(times))) @ times

        tests = [by_stratum(group) for group in (high, ~high)]
        both = (tests[0] > 0) & (tests[1] > 0)
        found, reference = {method: {} for method in called}, {}
        for method in [like, *called.columns.drop(like)]:
            calls = [by_stratum(group & called[method][used].to_numpy()) for group in (high, ~high)]
            with np.errstate(divide="ignore", invalid="ignore"):
                as_low = np.where(both, tests[0] * calls[1] / tests[1], 0)
                shares = {"as called": [c.sum(axis=0) / t.sum(axis=0) for c, t in zip(calls, tests, strict=True)],
                          "matched": [x.sum(axis=0) / np.where(both, tests[0], 0).sum(axis=0) for x in (np.where(both, calls[0], 0), as_low)]}  # fmt: skip
                for name, (a, b) in shares.items():
                    ratio = a / b
                    relative = ratio / reference.setdefault(name, ratio)
                    found[method][name] = {"high": round(a[0], 4), "low": round(b[0], 4), "ratio": _number(ratio[0]), "95%": _interval(ratio),
                                           "to like": _number(relative[0]), "to like, 95%": _interval(relative)}  # fmt: skip
        out[str(level)] = {"variants": {"high": len(np.unique(place[high])), "low": len(np.unique(place[~high]))}, "like": like, "methods": found}
    return out


def direction(called: pd.DataFrame, rank: pd.DataFrame, skew: pd.DataFrame, variant: pd.Series, pip: pd.Series, effect: pd.Series, like: str,
              high_pip: tuple[float, ...] = HIGH_PIP, seed: int = 1) -> dict:  # fmt: skip
    """Do the skews that a method calls have the direction of the known effect of the variant, for example on the expression of a gene?

    Tests as for enrichment(); `skew` is what each method says, and `effect` belongs to the variant: positive if the alternative allele has more. Wrong calls agree
    half of the time. Right ones do not always agree either, because the variant acts in another cell, or because another one is causal, but the less so the higher
    the PIP. A variant counts once, with the share of its calls that agree. Also for lists as long as that of the method `like`, because a longer list has smaller skews; `rank` says in
    what order a method would call. Methods without a rank have none. Variants are drawn again for the interval, with all their tests."""
    pip, effect = (variant.map(known).to_numpy(dtype=float) for known in (pip, effect))
    lists = {"as called": called, "equal lists": rank.rank(method="first") <= called[like].sum()}
    used = (pip >= min(high_pip)) & np.isfinite(effect) & (effect != 0)
    place, names = pd.factorize(variant[used])
    pip, same = pip[used], np.sign(skew[used]).eq(np.sign(effect[used]), axis=0)
    times, out = _drawn_again(len(names), seed), {}
    for level in high_pip:
        found = {method: {} for method in called}
        for name, table in lists.items():
            for method in table:
                counted = table[method][used].to_numpy() & skew[method][used].notna().to_numpy() & (pip >= level)
                number, agree = (np.bincount(place[chosen], minlength=len(names)) for chosen in (counted, counted & same[method].to_numpy()))
                some = number > 0
                with np.errstate(divide="ignore", invalid="ignore"):
                    share = (times[:, some] @ (agree[some] / number[some])) / times[:, some].sum(axis=1)
                found[method][name] = {"calls": int(number.sum()), "variants": int(some.sum()), "same direction": _number(share[0]), "95%": _interval(share)}
        if any(result["as called"]["calls"] for result in found.values()):
            out[str(level)] = found
    return out


def _drawn_again(number: int, seed: int) -> np.ndarray:
    """How often each of `number` variants is in a sample of as many, drawn with replacement; one row per sample, and first the variants as they are."""
    rng = np.random.default_rng(seed)
    return np.vstack([np.ones(number), *(np.bincount(rng.integers(0, number, number), minlength=number) for _ in range(RESAMPLED))])


def _interval(values: np.ndarray) -> list[float] | None:
    """That holds 95% of the samples; the first value is not one of them."""
    return [_number(x) for x in np.quantile(values[1:], [0.025, 0.975])] if np.isfinite(values).all() else None


def _number(value: float) -> float | None:
    return round(float(value), 3) if np.isfinite(value) else None


def _found_in_order(p, right, nothing) -> float | None:
    """Share of the true effects in the longest list of smallest p-values of which at most 5% are false. This judges the order of the
    p-values only, whether or not they are too small."""
    order = np.argsort(p, kind="stable")
    good = right[order] & ~nothing[order]
    false = np.cumsum(~good) / np.arange(1, len(p) + 1)
    length = np.flatnonzero(false <= RANKED)
    return round(float(good[: length[-1] + 1].sum() / (~nothing).sum()), 4) if len(length) else 0.0


def _share(mask) -> float | None:
    return round(float(np.mean(mask)), 4) if len(mask) else None
