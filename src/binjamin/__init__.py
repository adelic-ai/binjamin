"""
binjamin — bin width estimation

All major methods in one place. Every function takes a 1-D array of values
(or inter-event intervals) and returns a scalar bin width estimate.

Suggested import:

    import binjamin as bj

    bj.auto(intervals)
    bj.freedman_diaconis(intervals)
    bj.bayesian_blocks(orders)

Methods returning a scalar bin width
-------------------------------------
    auto                — max(freedman_diaconis, sturges); numpy default
    freedman_diaconis   — 2·IQR·n^(-1/3); robust, no distributional assumption
    scott               — 3.5·σ·n^(-1/3); assumes normality
    sturges             — (max-min)/(1+log₂n); assumes normality, underbins large n
    rice                — (max-min)/(2·n^(1/3)); simple, no assumption
    sqrt                — (max-min)/√n; simplest
    doane               — Sturges adjusted for skewness
    stone               — cross-validation leave-one-out; slower, more accurate
    knuth               — maximum likelihood; optimal for uniform bins
    gcd_interval        — GCD of intervals; exact but brittle

Methods returning variable-width edges
----------------------------------------
    bayesian_blocks     — dynamic programming; best for non-stationary event data
"""

from .methods import (
    auto,
    freedman_diaconis,
    scott,
    sturges,
    rice,
    sqrt,
    doane,
    stone,
    knuth,
    gcd_interval,
    bayesian_blocks,
    bin,
)

from .coordinates import (
    Coordinate,
    factorize,
    to_int,
    divisors,
    lattice_members,
    smallest_divisor_gte,
    vec_add,
    vec_sub,
    vec_le,
    vec_min,
    vec_max,
    set_factorization_backend,
    clear_factorization_cache,
    factorization_cache_size,
)

from .lattice import (
    LatticeGeometry,
    lattice,
    grain_from_orders,
    suggest_cbin,
)

__all__ = [
    # Bin width estimation
    "auto",
    "freedman_diaconis",
    "scott",
    "sturges",
    "rice",
    "sqrt",
    "doane",
    "stone",
    "knuth",
    "gcd_interval",
    "bayesian_blocks",
    "bin",
    # Coordinates
    "Coordinate",
    "factorize",
    "to_int",
    "divisors",
    "lattice_members",
    "smallest_divisor_gte",
    "vec_add",
    "vec_sub",
    "vec_le",
    "vec_min",
    "vec_max",
    "set_factorization_backend",
    "clear_factorization_cache",
    "factorization_cache_size",
    # Lattice geometry
    "LatticeGeometry",
    "lattice",
    "grain_from_orders",
    "suggest_cbin",
]
