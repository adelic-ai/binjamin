"""
Tests for binjamin lattice geometry — coordinates, lattice(), LatticeGeometry.
"""

import pytest
import numpy as np
from binjamin import (
    factorize, to_int, divisors, lattice_members, smallest_divisor_gte,
    vec_add, vec_sub, vec_le, vec_min, vec_max,
    lattice, LatticeGeometry, grain_from_orders, suggest_cbin,
    Coordinate,
)


# ---------------------------------------------------------------------------
# Coordinates
# ---------------------------------------------------------------------------

def test_factorize_12():
    assert factorize(12) == {2: 2, 3: 1}

def test_factorize_1():
    assert factorize(1) == {}

def test_factorize_prime():
    assert factorize(7) == {7: 1}

def test_factorize_360():
    assert factorize(360) == {2: 3, 3: 2, 5: 1}

def test_to_int_roundtrip():
    for n in [1, 2, 12, 360, 921600]:
        assert to_int(factorize(n)) == n

def test_divisors_12():
    assert divisors(12) == (1, 2, 3, 4, 6, 12)

def test_divisors_1():
    assert divisors(1) == (1,)

def test_lattice_members_360_10():
    members = lattice_members(360, 10)
    assert 10 in members
    assert 360 in members
    assert all(360 % m == 0 for m in members)
    assert all(m % 10 == 0 for m in members)

def test_smallest_divisor_gte():
    assert smallest_divisor_gte(360, 50) == 60
    assert smallest_divisor_gte(360, 1) == 1
    assert smallest_divisor_gte(360, 360) == 360

def test_smallest_divisor_gte_no_match():
    with pytest.raises(ValueError):
        smallest_divisor_gte(10, 11)

def test_vec_add():
    assert vec_add({2: 1}, {3: 1}) == {2: 1, 3: 1}

def test_vec_sub():
    assert vec_sub({2: 2, 3: 1}, {2: 1}) == {2: 1, 3: 1}

def test_vec_sub_not_divisible():
    with pytest.raises(ValueError):
        vec_sub({2: 1}, {2: 2})

def test_vec_le():
    assert vec_le({2: 1}, {2: 2, 3: 1})
    assert not vec_le({2: 3}, {2: 2})

def test_vec_min():
    assert vec_min({2: 3, 3: 1}, {2: 1, 5: 2}) == {2: 1}

def test_vec_max():
    result = vec_max({2: 3, 3: 1}, {2: 1, 5: 2})
    assert result == {2: 3, 3: 1, 5: 2}


# ---------------------------------------------------------------------------
# suggest_cbin
# ---------------------------------------------------------------------------

def test_suggest_cbin_basic():
    # gcd(3600, 86400) = 3600, which clears grain 60 -> cbin = gcd (the coarsest valid bin)
    assert suggest_cbin(60, [3600, 86400]) == 3600

def test_suggest_cbin_grain_1():
    # gcd(256, 1024) = 256, which clears grain 1 -> cbin = gcd; grain 1 stays as zoom potential
    assert suggest_cbin(1, [256, 1024]) == 256

def test_suggest_cbin_grain_below_gcd():
    # grain 7 < gcd 3600: the gcd already clears the floor, so cbin = gcd (nothing to snap)
    assert suggest_cbin(7, [3600, 86400]) == 3600

def test_suggest_cbin_gcd_below_grain_warns():
    # gcd(60, 90) = 30 < grain 50: no common bin is as coarse as the floor -> warn, return gcd
    with pytest.warns(UserWarning):
        assert suggest_cbin(50, [60, 90]) == 30


# ---------------------------------------------------------------------------
# lattice()
# ---------------------------------------------------------------------------

def test_lattice_basic():
    geo = lattice([10, 30, 60, 360])
    assert isinstance(geo, LatticeGeometry)
    assert geo.cbin == 10  # gcd(10, 30, 60, 360) = 10
    assert 10 in geo.windows
    assert 360 in geo.windows

def test_lattice_invariants():
    geo = lattice([10, 30, 60, 360])
    # cbin divides all windows
    assert all(w % geo.cbin == 0 for w in geo.windows)
    # cbin divides horizon
    assert geo.horizon % geo.cbin == 0
    # all windows divide horizon
    assert all(geo.horizon % w == 0 for w in geo.windows)

def test_lattice_grain_lt_cbin():
    geo = lattice([256, 1024, 4096], grain=1)
    assert geo.grain == 1
    assert geo.cbin == 256  # gcd(windows)
    assert geo.grain < geo.cbin  # zoom potential

def test_lattice_explicit_cbin():
    geo = lattice([256, 1024, 4096], grain=1, cbin=256)
    assert geo.cbin == 256
    assert geo.grain == 1

def test_lattice_cbin_must_divide_windows():
    with pytest.raises(ValueError, match="does not divide"):
        lattice([10, 30, 60], cbin=7)

def test_lattice_eeg():
    """EEG with grain=1, windows at 256Hz multiples → cbin=256."""
    geo = lattice([256, 1024, 4096, 15360], grain=1)
    assert geo.cbin == 256
    assert geo.grain == 1
    assert 256 in geo.windows

def test_lattice_vix():
    """VIX daily data, windows in trading days."""
    geo = lattice([10, 20, 60, 180, 360])
    assert geo.cbin == 10
    assert 360 in geo.windows

def test_lattice_data_grain():
    """With data, data_grain is estimated."""
    orders = list(range(0, 1000, 5))
    geo = lattice([10, 30, 60], data=orders)
    assert geo.data_grain >= 1

def test_lattice_frozen():
    geo = lattice([10, 30])
    with pytest.raises(AttributeError):
        geo.cbin = 5

def test_lattice_members_contains_all_windows():
    geo = lattice([10, 30, 60, 360])
    for w in [10, 30, 60, 360]:
        assert w in geo.windows

def test_lattice_coordinates_per_window():
    geo = lattice([10, 30, 60, 360])
    assert len(geo.coordinates) == len(geo.windows)

def test_lattice_chain_invariant():
    """data_grain <= grain <= cbin."""
    geo = lattice([256, 1024, 4096], grain=1)
    assert geo.data_grain <= geo.grain
    assert geo.grain <= geo.cbin

def test_lattice_horizon_is_lcm():
    """Horizon should be lcm of windows and cbin."""
    from math import lcm
    from functools import reduce
    geo = lattice([10, 30, 60, 360])
    expected_h = reduce(lcm, list(geo.windows) + [geo.cbin])
    assert geo.horizon == expected_h
