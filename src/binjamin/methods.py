"""
binjamin.methods

All bin width estimation methods. Each scalar method returns a float
representing the estimated bin width. bayesian_blocks returns an array
of bin edges.

Input arrays are cast to float64. Zero-length or constant arrays raise
ValueError. All methods accept any 1-D array-like.
"""

from __future__ import annotations

import math
from math import gcd
from functools import reduce
from typing import Sequence

import numpy as np


def _prepare(data: Sequence) -> np.ndarray:
    a = np.asarray(data, dtype=np.float64).ravel()
    if len(a) == 0:
        raise ValueError("data must be non-empty")
    return a


def _numpy_width(data: np.ndarray, method: str) -> float:
    """Use numpy's histogram_bin_edges to derive a scalar bin width."""
    edges = np.histogram_bin_edges(data, bins=method)
    if len(edges) < 2:
        raise ValueError(f"numpy method '{method}' returned fewer than 2 edges")
    return float(edges[1] - edges[0])


# ---------------------------------------------------------------------------
# Scalar methods
# ---------------------------------------------------------------------------


def auto(data: Sequence) -> float:
    """
    max(freedman_diaconis, sturges) — numpy 'auto' rule.

    Takes the larger of the FD and Sturges bin widths, favouring the method
    that produces fewer, wider bins. Good general-purpose default.
    """
    return _numpy_width(_prepare(data), "auto")


def freedman_diaconis(data: Sequence) -> float:
    """
    h = 2 · IQR · n^(-1/3)

    Robust to outliers. Makes no distributional assumption. Best general-purpose
    method for data with unknown or non-normal distribution. Preferred default
    for inter-event interval data.

    Falls back to scott() when IQR is zero (uniformly spaced data).
    """
    return _numpy_width(_prepare(data), "fd")


def scott(data: Sequence) -> float:
    """
    h = 3.5 · σ · n^(-1/3)

    Optimal for normally distributed data. Sensitive to outliers (uses σ).
    Use freedman_diaconis() when the distribution is unknown or skewed.
    """
    return _numpy_width(_prepare(data), "scott")


def sturges(data: Sequence) -> float:
    """
    k = 1 + log₂(n) bins,  h = (max - min) / k

    Assumes normality. Tends to underbin for large n (n > 200). Fast and
    simple; adequate for small, near-normal datasets.
    """
    return _numpy_width(_prepare(data), "sturges")


def rice(data: Sequence) -> float:
    """
    k = 2 · n^(1/3) bins,  h = (max - min) / k

    No distributional assumption. Produces more bins than Sturges for large n.
    Simple alternative to freedman_diaconis when IQR is unavailable or
    uninformative.
    """
    return _numpy_width(_prepare(data), "rice")


def sqrt(data: Sequence) -> float:
    """
    k = √n bins,  h = (max - min) / √n

    Simplest rule. Used in some spreadsheet applications. No theoretical basis
    beyond convenience. Adequate for quick exploratory work.
    """
    return _numpy_width(_prepare(data), "sqrt")


def doane(data: Sequence) -> float:
    """
    Sturges adjusted for skewness.

    k = 1 + log₂(n) + log₂(1 + |g₁| · √(n(n+2) / (6(n-2))))

    where g₁ is the sample skewness. Better than Sturges for skewed or
    multimodal distributions. Reduces to Sturges when skewness is zero.
    """
    return _numpy_width(_prepare(data), "doane")


def stone(data: Sequence) -> float:
    """
    Leave-one-out cross-validation (Stone 1984).

    Minimises the integrated squared error of the histogram density estimate
    via cross-validation. Slower than parametric methods (O(n log n)) but
    makes no distributional assumption and adapts well to multimodal data.
    """
    return _numpy_width(_prepare(data), "stone")


def knuth(data: Sequence) -> float:
    """
    Maximum likelihood bin width (Knuth 2006).

    Maximises the posterior probability of the piecewise-constant histogram
    model. Assumes uniform bins. Iterative: O(n log n) per candidate k,
    evaluated over a range of k values.

    Reference: Knuth KH (2006). Optimal data-based binning for histograms.
    arXiv:physics/0605197.
    """
    a = _prepare(data)
    n = len(a)
    data_min, data_max = a.min(), a.max()
    if data_min == data_max:
        raise ValueError("data is constant; bin width is undefined")

    def log_posterior(k: int) -> float:
        edges = np.linspace(data_min, data_max, k + 1)
        counts, _ = np.histogram(a, bins=edges)
        return (
            n * math.log(k)
            + math.lgamma(k / 2)
            - math.lgamma(n + k / 2)
            - k * math.lgamma(0.5)
            + sum(math.lgamma(c + 0.5) for c in counts)
        )

    k_max = max(2, int(round(math.sqrt(n) * 2)))
    ks = range(1, k_max + 1)
    best_k = max(ks, key=log_posterior)
    return (data_max - data_min) / best_k


def gcd_interval(data: Sequence) -> float:
    """
    GCD of inter-event intervals.

    Lattice-native method: the result divides every observed gap exactly,
    giving the finest bin width that is arithmetically coherent with the data.

    Brittle: one irregular gap (clock jitter, dropped event, sub-unit
    timestamp precision) can produce a pathologically small result. Best used
    on clean, regularly-sampled data or integer-valued sequences.

    Returns the GCD of all positive pairwise-adjacent differences.
    """
    a = np.asarray(data, dtype=np.int64).ravel()
    a = np.sort(a)
    diffs = np.diff(a)
    diffs = diffs[diffs > 0]
    if len(diffs) == 0:
        raise ValueError("no positive intervals found in data")
    result = int(reduce(gcd, diffs.tolist()))
    return float(result)


# ---------------------------------------------------------------------------
# Variable-width method
# ---------------------------------------------------------------------------


def bayesian_blocks(data: Sequence, p0: float = 0.05) -> np.ndarray:
    """
    Bayesian blocks — optimal variable-width bin edges (Scargle et al. 2013).

    Partitions the data into blocks of constant event rate using dynamic
    programming. Unlike scalar methods, the result is a set of edges that
    adapts to local density changes — wide bins where data is sparse, narrow
    bins where it is dense.

    Parameters
    ----------
    data : sequence of float or int
        Event positions or timestamps. Need not be sorted.
    p0 : float, default 0.05
        False-positive rate for new change points. Lower values produce
        fewer, wider blocks. Typical range: 0.01–0.20.

    Returns
    -------
    np.ndarray
        Sorted array of bin edges, length = (number of blocks + 1).

    Reference: Scargle JD et al. (2013). Studies in Astronomical Time Series
    Analysis. VI. ApJ 764:167. doi:10.1088/0004-637X/764/2/167
    """
    a = np.sort(_prepare(data))
    n = len(a)

    # Prior on number of change points (eq. 21 in Scargle 2013)
    ncp_prior = 4 - math.log(73.53 * p0 * (n ** -0.478))

    # Cell widths and counts for unit-width cells at each event
    edges = np.concatenate([a, [a[-1] + 1]])
    block_length = a[-1] - a

    # Dynamic programming
    best = np.zeros(n, dtype=np.float64)
    last = np.zeros(n, dtype=np.int64)

    for r in range(n):
        # Width of blocks ending at r, starting at k
        width = block_length[:r + 1] - block_length[r] + (edges[r + 1] - edges[r])
        count = np.arange(r + 1, 0, -1, dtype=np.float64)

        # Fitness: Poisson log-likelihood for each candidate block start k
        with np.errstate(divide="ignore", invalid="ignore"):
            fit = count * (np.log(count) - np.log(width))
        fit[~np.isfinite(fit)] = 0.0

        # Add best score for blocks before k, minus change-point prior
        prior = np.concatenate([[0.0], best[:r]]) - ncp_prior
        total = fit + prior

        best[r] = total.max()
        last[r] = total.argmax()

    # Backtrack to find change points
    change_points = []
    i = n - 1
    while i >= 0:
        change_points.append(i)
        i = last[i] - 1

    change_points.reverse()
    return np.concatenate([a[change_points], [a[-1]]])


# ---------------------------------------------------------------------------
# Binning artifact
# ---------------------------------------------------------------------------

_SCALAR_METHODS = {
    "auto": auto,
    "freedman_diaconis": freedman_diaconis,
    "scott": scott,
    "sturges": sturges,
    "rice": rice,
    "sqrt": sqrt,
    "doane": doane,
    "stone": stone,
    "knuth": knuth,
}


def bin(
    data: Sequence,
    method: str = "auto",
    p0: float = 0.05,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Bin data using the specified method and return edges and counts.

    A single-call interface: selects bin width, constructs edges, and
    counts observations per bin. For exploratory analysis and general use.

    Parameters
    ----------
    data : sequence of float or int
        The values to bin. 1-D array-like.
    method : str, default 'auto'
        Bin width method. One of:
            'auto', 'freedman_diaconis', 'scott', 'sturges', 'rice',
            'sqrt', 'doane', 'stone', 'knuth'  — uniform-width bins
            'bayesian_blocks'                   — variable-width bins
    p0 : float, default 0.05
        False-positive rate for new change points. Only used when
        method='bayesian_blocks'.

    Returns
    -------
    edges : np.ndarray
        Bin boundaries. Length = number of bins + 1.
    counts : np.ndarray
        Number of observations in each bin. Length = number of bins.

    Examples
    --------
    >>> edges, counts = bin(data)
    >>> edges, counts = bin(data, method='freedman_diaconis')
    >>> edges, counts = bin(data, method='bayesian_blocks', p0=0.02)
    """
    a = _prepare(data)

    if method == "bayesian_blocks":
        edges = bayesian_blocks(a, p0=p0)
        edges[0] = min(edges[0], a.min())
        edges[-1] = max(edges[-1], a.max())
    elif method in _SCALAR_METHODS:
        h = _SCALAR_METHODS[method](a)
        edges = np.arange(a.min(), a.max() + h, h)
    else:
        raise ValueError(
            f"unknown method {method!r}. Choose from: "
            + ", ".join([*_SCALAR_METHODS, "bayesian_blocks"])
        )

    counts, edges = np.histogram(a, bins=edges)
    return edges, counts
