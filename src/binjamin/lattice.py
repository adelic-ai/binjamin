"""
binjamin.lattice

Lattice geometry derivation — the single canonical path from
windows + data to a complete measurement space.

    import binjamin as bj

    geo = bj.lattice(windows=[10, 30, 60, 360])
    geo = bj.lattice(windows=[256, 1024, 4096], data=intervals)
    geo = bj.lattice(windows=[256, 1024, 4096], grain=1, cbin=256)

LatticeGeometry is a frozen dataclass — the canonical family.
It holds the complete measurement space: grain, cbin, horizon,
windows, prime basis, coordinates, and all lattice members.

The invariant chain: data_grain <= grain <= cbin | windows | H
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import reduce
from math import gcd
from typing import Dict, Optional, Sequence, Tuple

import numpy as np

from .coordinates import (
    Coordinate,
    divisors,
    factorize,
    lattice_members,
    smallest_divisor_gte,
)


@dataclass(frozen=True)
class LatticeGeometry:
    """The canonical family — a complete measurement space.

    This is the coordinate system. SamplingPlan (in SF) selects
    a path through it (window subset, hops).

    Invariants:
        data_grain <= grain <= cbin
        cbin | w for all w in windows
        cbin | H
        w | H for all w in windows
        H = lcm(windows + [cbin])
    """
    data_grain: int
    grain: int
    cbin: int
    horizon: int
    windows: Tuple[int, ...]
    prime_basis: Coordinate
    coordinates: Tuple[Coordinate, ...]
    members: Tuple[int, ...]

    def describe(self) -> None:
        """Print the geometry."""
        print(f"LatticeGeometry")
        print(f"  data_grain  {self.data_grain}")
        print(f"  grain       {self.grain}")
        print(f"  cbin        {self.cbin}")
        print(f"  horizon     {self.horizon}")
        print(f"  basis       {self.prime_basis}")
        print(f"  windows     {len(self.windows)}  [{self.windows[0]} .. {self.windows[-1]}]")
        print(f"  members     {len(self.members)}  (full Div(H))")

    def __repr__(self) -> str:
        return (
            f"LatticeGeometry(cbin={self.cbin}, horizon={self.horizon}, "
            f"windows={len(self.windows)}, basis={self.prime_basis})"
        )


def grain_from_orders(
    orders: Sequence[int],
    method: str = "freedman_diaconis",
) -> int:
    """
    Estimate data_grain from a sequence of primary_order values.

    Uses binjamin bin-width estimation on inter-event intervals.

    Parameters
    ----------
    orders : sequence of int
        primary_order values. Need not be sorted.
    method : str
        Bin width estimation method. Default: freedman_diaconis.

    Returns
    -------
    int
        Estimated data grain (raw cadence).
    """
    from . import methods as bj

    intervals = np.diff(np.sort(np.asarray(orders, dtype=np.int64)))
    intervals = intervals[intervals > 0]

    if len(intervals) == 0:
        return 1
    elif len(intervals) < 3:
        return max(1, int(intervals.min()))
    else:
        estimator = getattr(bj, method)
        return max(1, round(estimator(intervals)))


def suggest_cbin(grain: int, windows: Sequence[int]) -> int:
    """
    Suggest cbin: the coarsest bin that divides all windows and is >= grain.

    cbin must divide every w, so it must divide gcd(windows).
    Returns gcd(windows) when it is >= grain (the coarsest valid choice).
    Falls back to the largest divisor of gcd(windows) that is >= grain
    only when gcd(windows) < grain.

    Parameters
    ----------
    grain : int
        Lower bound (data_grain or analysis grain).
    windows : sequence of int
        Desired analysis windows.

    Returns
    -------
    int
    """
    if not windows:
        raise ValueError("windows must be non-empty")
    common = reduce(gcd, windows)

    if common >= grain:
        # GCD divides all windows and is >= grain — use it directly.
        # This is the coarsest valid cbin.
        return common

    # gcd(W) < grain: windows are finer than data supports.
    # Return the largest divisor of common that is >= grain,
    # or common itself with a warning if none exists.
    divs = divisors(common)
    for d in reversed(divs):
        if d >= grain:
            return d

    import warnings
    warnings.warn(
        f"GCD of windows ({common}) is finer than "
        f"grain ({grain}). Analysis resolution exceeds "
        f"what the data supports.",
        stacklevel=2,
    )
    return common


def lattice(
    windows: Sequence[int],
    grain: Optional[int] = None,
    cbin: Optional[int] = None,
    data: Optional[Sequence[int]] = None,
    horizon: Optional[int] = None,
    method: str = "freedman_diaconis",
) -> LatticeGeometry:
    """
    Derive a complete lattice geometry from windows and optional data.

    This is the single canonical derivation path. All geometry
    comes from here.

    Parameters
    ----------
    windows : sequence of int
        Desired analysis windows. Required.
    grain : int, optional
        Latent finer target. Defaults to data_grain if data given, else 1.
    cbin : int, optional
        Materialized resolution. Defaults to gcd(windows) snapped to >= grain.
    data : sequence of int, optional
        primary_order values for data_grain estimation.
    horizon : int, optional
        Override derived horizon.
    method : str
        Grain estimation method (only used if data given and grain not set).

    Returns
    -------
    LatticeGeometry

    Examples
    --------
    >>> geo = lattice([10, 30, 60, 360])
    >>> geo.cbin
    10

    >>> geo = lattice([256, 1024, 4096], data=range(921600))
    >>> geo.cbin
    256

    >>> geo = lattice([256, 1024, 4096], grain=1, cbin=256)
    >>> geo.grain
    1
    """
    if not windows:
        raise ValueError("windows must be non-empty")

    ws = sorted(set(int(w) for w in windows))

    # 1. Estimate data_grain
    if data is not None:
        data_g = grain_from_orders(data, method=method)
    else:
        data_g = 1

    # 2. Derive grain (latent finer target)
    if grain is not None:
        g = int(grain)
    else:
        g = data_g

    if g < data_g:
        import warnings
        warnings.warn(
            f"grain ({g}) is finer than data_grain ({data_g}). "
            f"Analysis may exceed data resolution.",
            stacklevel=2,
        )

    # 3. Derive cbin (materialized resolution)
    if cbin is not None:
        cb = int(cbin)
    else:
        # Default: gcd(windows) snapped to >= grain
        common = reduce(gcd, ws)
        if common >= g:
            cb = common
        else:
            cb = suggest_cbin(g, ws)

    # 4. Validate cbin
    if cb < g:
        import warnings
        warnings.warn(
            f"cbin ({cb}) is finer than grain ({g}).",
            stacklevel=2,
        )

    bad = [w for w in ws if w % cb != 0]
    if bad:
        raise ValueError(
            f"cbin {cb} does not divide windows {bad}. "
            f"All windows must be multiples of cbin."
        )

    # 5. Derive horizon
    if horizon is not None:
        H = int(horizon)
    else:
        all_vals = ws + [cb]
        H = reduce(lambda a, b: a * b // gcd(a, b), all_vals)

    # Validate
    if H % cb != 0:
        raise ValueError(f"cbin {cb} does not divide horizon {H}")
    for w in ws:
        if H % w != 0:
            raise ValueError(f"window {w} does not divide horizon {H}")

    # 6. Build geometry
    ratio = H // cb
    prime_basis = factorize(ratio) if ratio > 1 else {}

    members = lattice_members(H, cb)

    # Active domain: windows that are lattice members in [cbin, max(W)]
    valid = set(members)
    max_w = max(ws)
    active = sorted(
        w for w in valid
        if w >= cb and w <= max_w
    )

    coords = tuple(
        factorize(w // cb) if w > cb else {}
        for w in active
    )

    return LatticeGeometry(
        data_grain=data_g,
        grain=g,
        cbin=cb,
        horizon=H,
        windows=tuple(active),
        prime_basis=prime_basis,
        coordinates=coords,
        members=members,
    )
