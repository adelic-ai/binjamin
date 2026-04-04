"""
binjamin.coordinates

Prime exponent coordinate system for the integers.

Every positive integer n maps uniquely to a coordinate vector:

    n = p1^a1 * p2^a2 * ... * pk^ak  <-->  (a1, a2, ..., ak)

Under this embedding:
    multiplication   <-->  coordinate addition
    divisibility     <-->  coordinate-wise <=
    gcd              <-->  coordinate-wise min
    lcm              <-->  coordinate-wise max

Factorization backend: internal wheel trial division (6k±1, up to √n).
Fast for all integers this system encounters (<= 10^7).

Original implementation by Shun Richard Honda (upfpy, 2002-2013).
"""

from __future__ import annotations

import time
from typing import Callable, Dict, Tuple

# A Coordinate maps prime -> exponent.
# e.g. 12 = 2^2 * 3^1  -->  {2: 2, 3: 1}
Coordinate = Dict[int, int]


# ---------------------------------------------------------------------------
# Factorization
# ---------------------------------------------------------------------------

def _wheel_factorize(n: int) -> Coordinate:
    """
    Trial division with 6k±1 wheel.

    Every prime > 3 is of the form 6k-1 or 6k+1. Check 2 and 3 first,
    then only 6k±1 candidates up to √n.
    """
    if n < 1:
        raise ValueError(f"factorize requires a positive integer, got {n}")
    if n == 1:
        return {}

    factors: Coordinate = {}
    remaining = n

    while remaining % 2 == 0:
        factors[2] = factors.get(2, 0) + 1
        remaining //= 2

    while remaining % 3 == 0:
        factors[3] = factors.get(3, 0) + 1
        remaining //= 3

    k = 1
    while True:
        candidate = 6 * k - 1
        if candidate * candidate > remaining:
            break
        while remaining % candidate == 0:
            factors[candidate] = factors.get(candidate, 0) + 1
            remaining //= candidate

        candidate = 6 * k + 1
        if candidate * candidate > remaining:
            break
        while remaining % candidate == 0:
            factors[candidate] = factors.get(candidate, 0) + 1
            remaining //= candidate

        k += 1

    if remaining > 1:
        factors[remaining] = factors.get(remaining, 0) + 1

    return factors


# Cache
_cache: Dict[int, Coordinate] = {}
_backend: Callable[[int], Coordinate] = _wheel_factorize
_TIMING_THRESHOLD: float = 0.01


def factorize(n: int) -> Coordinate:
    """
    Return the prime exponent coordinate of integer n.

    factorize(1)   -> {}
    factorize(12)  -> {2: 2, 3: 1}
    factorize(360) -> {2: 3, 3: 2, 5: 1}
    """
    if n in _cache:
        return _cache[n]

    t0 = time.monotonic()
    result = _backend(n)
    elapsed = time.monotonic() - t0

    _cache[n] = result

    if elapsed > _TIMING_THRESHOLD and _backend is _wheel_factorize:
        print(
            f"[binjamin] factorize({n}) took {elapsed*1000:.1f}ms. "
            f"For large integers consider: "
            f"set_factorization_backend('sympy')"
        )

    return result


def set_factorization_backend(backend) -> None:
    """Set factorization backend: 'wheel', 'sympy', or callable."""
    global _backend
    if backend == "wheel":
        _backend = _wheel_factorize
    elif backend == "sympy":
        try:
            from sympy import factorint
        except ImportError:
            raise ImportError("sympy is not installed.")

        def _sympy(n):
            if n < 1:
                raise ValueError(f"factorize requires a positive integer, got {n}")
            if n == 1:
                return {}
            return dict(factorint(n))

        _backend = _sympy
    elif callable(backend):
        _backend = backend
    else:
        raise ValueError(f"Unknown backend {backend!r}.")


def clear_factorization_cache() -> None:
    """Clear the factorization cache."""
    _cache.clear()


def factorization_cache_size() -> int:
    """Return number of cached factorizations."""
    return len(_cache)


# ---------------------------------------------------------------------------
# Integer reconstruction
# ---------------------------------------------------------------------------

def to_int(coord: Coordinate) -> int:
    """Reconstruct the integer from its coordinate. Inverse of factorize."""
    result = 1
    for prime, exp in coord.items():
        result *= prime ** exp
    return result


# ---------------------------------------------------------------------------
# Divisors and lattice members
# ---------------------------------------------------------------------------

def divisors(n: int) -> Tuple[int, ...]:
    """All positive divisors of n in ascending order."""
    coord = factorize(n)
    result = [1]
    for prime, exp in coord.items():
        result = [d * prime**e for d in result for e in range(exp + 1)]
    return tuple(sorted(result))


def lattice_members(horizon: int, cbin: int) -> Tuple[int, ...]:
    """
    All valid window sizes: divisors of horizon that are multiples of cbin.
    """
    if horizon % cbin != 0:
        raise ValueError(f"cbin {cbin} must divide horizon {horizon}")
    ratio = horizon // cbin
    return tuple(d * cbin for d in divisors(ratio))


def smallest_divisor_gte(n: int, floor: int) -> int:
    """Smallest divisor of n that is >= floor."""
    for d in divisors(n):
        if d >= floor:
            return d
    raise ValueError(f"No divisor of {n} is >= {floor}")


# ---------------------------------------------------------------------------
# Vector arithmetic
# ---------------------------------------------------------------------------

def vec_add(a: Coordinate, b: Coordinate) -> Coordinate:
    """Add coordinates (= multiply integers)."""
    result = dict(a)
    for prime, exp in b.items():
        result[prime] = result.get(prime, 0) + exp
    return {p: e for p, e in result.items() if e != 0}


def vec_sub(a: Coordinate, b: Coordinate) -> Coordinate:
    """Subtract coordinates (= divide integers). b must divide a."""
    result = dict(a)
    for prime, exp in b.items():
        new_exp = result.get(prime, 0) - exp
        if new_exp < 0:
            raise ValueError(f"vec_sub: {b} does not divide {a}")
        result[prime] = new_exp
    return {p: e for p, e in result.items() if e != 0}


def vec_le(a: Coordinate, b: Coordinate) -> bool:
    """True if a divides b (coordinate-wise <=)."""
    for prime, exp in a.items():
        if b.get(prime, 0) < exp:
            return False
    return True


def vec_min(a: Coordinate, b: Coordinate) -> Coordinate:
    """Coordinate-wise min (= gcd)."""
    primes = set(a) | set(b)
    result = {p: min(a.get(p, 0), b.get(p, 0)) for p in primes}
    return {p: e for p, e in result.items() if e != 0}


def vec_max(a: Coordinate, b: Coordinate) -> Coordinate:
    """Coordinate-wise max (= lcm)."""
    primes = set(a) | set(b)
    result = {p: max(a.get(p, 0), b.get(p, 0)) for p in primes}
    return {p: e for p, e in result.items() if e != 0}
