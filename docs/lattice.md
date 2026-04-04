# Lattice Geometry

Binjamin derives the complete measurement space for multiscale analysis. Given a set of desired analysis windows, `bj.lattice()` computes the unique set of artifact-free, perfectly nested window sizes and their coordinate system.

## Why not just pick windows?

If you choose arbitrary window sizes, two things go wrong:

1. **Boundary artifacts.** A window of size 7 doesn't tile evenly into a signal of length 30. You get a partial bin at the end — an artifact that distorts features near the boundary.

2. **Inconsistent nesting.** Windows of size 7 and 10 don't nest — you can't partition a 10-bin window into whole 7-bin sub-windows. Features at these two scales aren't structurally related.

The divisibility lattice fixes both. If all windows divide a common horizon H, every window tiles H exactly and every smaller window nests perfectly into every larger one.

## The derivation

```python
geo = bj.lattice([10, 30, 60, 360])
```

1. **cbin** = `gcd(windows)` = 10. The finest resolution the window family permits.
2. **horizon** = `lcm(windows + [cbin])` = 360. The smallest number all windows divide.
3. **windows** = all divisors of 360 that are multiples of 10: (10, 12, 15, 18, 20, 30, 36, 40, 60, 90, 120, 180, 360). These are the complete set of artifact-free, nested window sizes.

You asked for 4 windows. You got 13 — the lattice fills in every valid scale between your finest and coarsest. Each one nests perfectly.

## grain, cbin, and data_grain

Three related concepts:

- **data_grain** — the raw cadence of the data. Estimated from inter-event intervals, or set from domain knowledge (e.g., 1/256 second for 256 Hz EEG).
- **grain** — the finest admissible analysis resolution. Must be >= data_grain. This is the floor — you can't analyze finer than the data supports.
- **cbin** — the materialized computational resolution. Must be >= grain and must divide all windows. This is what the analysis actually runs at.

The chain: `data_grain <= grain <= cbin`

When `grain < cbin`, zoom is possible — you can re-analyze a subset of the data at finer resolution by choosing a smaller window family whose gcd is closer to grain.

When `grain = cbin`, you're fully refined — the analysis is running at the finest admissible resolution.

### Defaults

- `data_grain`: estimated from data if `data=` is passed, else 1
- `grain`: defaults to `data_grain`
- `cbin`: defaults to `gcd(windows)`, snapped up to >= grain if necessary

### Explicit control

```python
# EEG: data is at sample level (grain=1), analyze at 1-second bins (cbin=256)
geo = bj.lattice([256, 1024, 4096], grain=1, cbin=256)

# Override horizon for a richer lattice
geo = bj.lattice([10, 30, 60], horizon=720)
```

## LatticeGeometry

The return type is a frozen dataclass:

```python
@dataclass(frozen=True)
class LatticeGeometry:
    data_grain: int
    grain: int
    cbin: int
    horizon: int
    windows: tuple[int, ...]
    prime_basis: dict[int, int]
    coordinates: tuple[dict[int, int], ...]
    members: tuple[int, ...]
```

- `windows` — the active domain: Div(H) ∩ [cbin, max(requested windows)]
- `members` — full Div(H): all lattice members, not just the active domain
- `coordinates` — prime exponent vector for each window (e.g., `{2: 1, 3: 1}` for window 60 when cbin=10)
- `prime_basis` — factorization of horizon // cbin: the "shape" of the lattice

`geo.describe()` prints a summary.

## Helper functions

```python
bj.grain_from_orders(orders)           # estimate data_grain from inter-event intervals
bj.grain_from_orders(orders, method="gcd_interval")  # exact for regular data
bj.suggest_cbin(grain, windows)        # finest cbin >= grain that divides all windows
```

## The math

The divisibility lattice of H is:

```
Div(H) = {d > 0 : d | H}
```

By the Fundamental Theorem of Arithmetic, this decomposes as a product of independent chains:

```
Div(H) ≅ {0, ..., v₂(H)} × {0, ..., v₃(H)} × {0, ..., v₅(H)} × ...
```

Each prime is an independent scale axis. Moving one step on the prime-2 axis doubles the window. Moving on prime-3 triples it. The coordinates are the prime exponents.

For the full treatment: see the [SignalForge paper](https://github.com/adelic-ai/signalforge) (arXiv preprint forthcoming).
