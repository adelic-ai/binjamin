"""Tests for binjamin bin width estimation methods."""

import numpy as np
import pytest
import binjamin as bj


RNG = np.random.default_rng(42)
NORMAL = RNG.normal(loc=0, scale=1, size=500)
UNIFORM = RNG.uniform(0, 100, size=500)
INTERVALS = np.sort(RNG.integers(0, 10000, size=200).astype(float))
REGULAR = np.arange(0, 3600, 60, dtype=float)


# ---------------------------------------------------------------------------
# Scalar methods — basic sanity: positive, finite, sensible range
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("fn", [
    bj.auto,
    bj.freedman_diaconis,
    bj.scott,
    bj.sturges,
    bj.rice,
    bj.sqrt,
    bj.doane,
    bj.stone,
    bj.knuth,
])
def test_scalar_positive(fn):
    h = fn(NORMAL)
    assert h > 0
    assert np.isfinite(h)


@pytest.mark.parametrize("fn", [
    bj.auto,
    bj.freedman_diaconis,
    bj.scott,
    bj.sturges,
    bj.rice,
    bj.sqrt,
    bj.doane,
    bj.stone,
    bj.knuth,
])
def test_scalar_uniform(fn):
    h = fn(UNIFORM)
    assert h > 0
    assert np.isfinite(h)


def test_gcd_interval_regular():
    assert bj.gcd_interval(REGULAR) == 60.0


def test_gcd_interval_simple():
    assert bj.gcd_interval([0, 3, 6, 9, 12]) == 3.0


def test_gcd_interval_no_positive():
    with pytest.raises(ValueError):
        bj.gcd_interval([5, 5, 5])


# ---------------------------------------------------------------------------
# bayesian_blocks
# ---------------------------------------------------------------------------

def test_bayesian_blocks_returns_edges():
    edges = bj.bayesian_blocks(INTERVALS)
    assert isinstance(edges, np.ndarray)
    assert len(edges) >= 2
    assert np.all(np.diff(edges) >= 0)


def test_bayesian_blocks_sorted_input():
    shuffled = RNG.permutation(INTERVALS)
    edges = bj.bayesian_blocks(shuffled)
    assert len(edges) >= 2


# ---------------------------------------------------------------------------
# Edge cases
# ---------------------------------------------------------------------------

def test_empty_raises():
    with pytest.raises(ValueError):
        bj.auto([])


def test_constant_knuth_raises():
    with pytest.raises(ValueError):
        bj.knuth([5, 5, 5, 5])


def test_small_n():
    h = bj.freedman_diaconis([1, 2, 3])
    assert h > 0


# ---------------------------------------------------------------------------
# bin()
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("method", [
    "auto", "freedman_diaconis", "scott", "sturges",
    "rice", "sqrt", "doane", "stone", "knuth", "bayesian_blocks",
])
def test_bin_returns_edges_and_counts(method):
    edges, counts = bj.bin(NORMAL, method=method)
    assert len(edges) == len(counts) + 1
    assert counts.sum() == len(NORMAL)
    assert np.all(counts >= 0)


def test_bin_default_method():
    edges, counts = bj.bin(NORMAL)
    assert len(edges) >= 2


def test_bin_unknown_method():
    with pytest.raises(ValueError):
        bj.bin(NORMAL, method="bad_method")
