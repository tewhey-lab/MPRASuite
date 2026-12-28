"""DESeq2-compatible size factors, dispersions and Wald tests, and the R statistics around them.

The numbers follow DESeq2 1.34.0 as MPRAmodel calls it: `DESeq(fitType="local", betaPrior=FALSE,
minReplicatesForReplace=Inf)` and `results(cooksCutoff=FALSE, independentFiltering=FALSE)`.

Counts are genes x samples, design matrices samples x coefficients. Genes without any count are NaN
throughout, where DESeq2 has NA. `threads=0` uses every available core; results do not depend on it.

docs/NUMERICS.md explains how exactly the numbers agree and what to observe when changing the engine.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import _native


@dataclass(frozen=True)
class Dispersions:
    """Result of `estimate_dispersions`, one value per gene unless noted; DESeq2 names in brackets."""

    base_mean: np.ndarray  # mean normalised count [baseMean]
    base_var: np.ndarray  # its variance [baseVar]
    gene_est: np.ndarray  # maximum likelihood estimate [dispGeneEst]
    gene_iterations: np.ndarray  # [dispGeneIter]; 0 for genes without counts
    fit: np.ndarray  # trend at the gene's mean [dispFit]
    map: np.ndarray  # estimate shrunk towards the trend [dispMAP]
    map_iterations: np.ndarray  # [dispIter]; 0 for genes without counts
    final: np.ndarray  # `map`, or `gene_est` for outliers [dispersion]
    outlier: np.ndarray  # too far above the trend to be shrunk [dispOutlier]
    prior_var: float  # variance of the log-normal prior [dispPriorVar]
    var_log_disp_ests: float  # robust variance of log(gene_est / fit) [varLogDispEsts]


@dataclass(frozen=True)
class Results:
    """One Wald test per gene."""

    lfc: np.ndarray  # log2 fold change
    se: np.ndarray
    stat: np.ndarray
    pvalue: np.ndarray


class WaldFit:
    """Coefficients of every gene on the log2 scale, from `nbinom_wald_test`.

    beta, beta_se   genes x coefficients
    converged       False also for genes without counts
    iterations      of the regression; 100 if it failed, 0 for genes without counts
    optimised       the regression diverged, mostly because of zeros next to sizeable counts in one group, and
                    L-BFGS-B took over. It stops about 1e-4 short of the maximum, so the numbers that R gives
                    for these genes change with the processor.
    """

    def __init__(self, native):
        self._native = native
        self.beta = native.beta()
        self.beta_se = native.beta_se()
        self.converged = native.converged()
        self.iterations = native.iterations()
        self.optimised = native.optimised()

    def coefficient(self, j: int, samples=None) -> Results:
        """Test coefficient `j`, like `results(name=...)`.

        `samples`, a boolean mask of the samples in the two groups that the coefficient compares, gives
        `results(contrast=c(factor, level, reference))`: genes without counts in both groups then get a log2
        fold change of 0 and a p-value of 1.
        """
        mask = None if samples is None else np.ascontiguousarray(samples, dtype=bool)
        return Results(*self._native.coefficient(j, mask))

    def contrast(self, weights) -> Results:
        """Test a linear combination of coefficients, like `results(contrast=<numeric or list>)`.

        When weights of both signs are given, genes without counts in the samples they involve get a log2 fold
        change of 0 and a p-value of 1.
        """
        return Results(*self._native.contrast(_vector(weights)))


def estimate_size_factors(counts) -> np.ndarray:
    """Median-of-ratios size factors, from the genes counted in every sample."""
    return _native.stats_size_factors(_matrix(counts))


def estimate_dispersions(
    counts, size_factors, design, *, fit_type: str = "local", threads: int = 0
) -> Dispersions:
    """Gene-wise, trended and shrunken dispersions.

    fit_type: "local", the trend is a smooth curve over the mean count; a ValueError if there are too few genes for
    one. "mean": it is the average of all genes.
    """
    estimates = _native.stats_dispersions(_matrix(counts), _vector(size_factors), _matrix(design), fit_type, threads)
    return Dispersions(**estimates)


def nbinom_wald_test(counts, size_factors, dispersions, design, *, threads: int = 0) -> WaldFit:
    """Fit the negative binomial GLM of every gene at the given dispersions.

    `dispersions` may be NaN only for genes without counts.
    """
    return WaldFit(
        _native.stats_wald(
            _matrix(counts), _vector(size_factors), _vector(dispersions), _matrix(design), threads
        )
    )


def p_adjust(p, method: str = "BH") -> np.ndarray:
    """R's `p.adjust` for "BH" and "bonferroni"; NaN stays NaN and is not counted as a test."""
    return _native.stats_p_adjust(_vector(p), method)


def density_mode(x) -> float:
    """x at the maximum of R's `density(x, na.rm=TRUE)`, a point of its 512-point grid."""
    return _native.stats_density_mode(_vector(x))


def paired_t_test(a, b) -> tuple[np.ndarray, np.ndarray]:
    """Row-wise `t.test(a, b, paired=TRUE)`: (statistic, two-sided p-value).

    Pairs with a NaN are dropped. The result is NaN where R stops with an error, that is with fewer than two
    pairs or constant differences.
    """
    return _native.stats_paired_t_test(_matrix(a), _matrix(b))


def _matrix(values) -> np.ndarray:
    array = np.ascontiguousarray(values, dtype=np.float64)
    if array.ndim != 2:
        raise ValueError(f"expected a matrix, got an array with {array.ndim} dimension(s)")
    return array


def _vector(values) -> np.ndarray:
    array = np.asarray(values, dtype=np.float64)
    if array.ndim != 1:
        raise ValueError(f"expected a vector, got an array with {array.ndim} dimension(s)")
    return np.ascontiguousarray(array)
