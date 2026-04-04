# binjamin

**Bin width estimation and lattice geometry — from data to measurement space.**

```python
import binjamin as bj

# Estimate bin width
bj.freedman_diaconis(intervals)

# Derive a complete measurement space
geo = bj.lattice(windows=[10, 30, 60, 360])
# geo.cbin=10, geo.horizon=360, geo.windows=(10, 12, 15, 18, 20, ...)

# From data + windows
geo = bj.lattice(windows=[256, 1024, 4096], data=sample_indices)
# Estimates data grain, derives cbin, horizon, coordinates

# Prime factorization and coordinate system
bj.factorize(360)    # {2: 3, 3: 2, 5: 1}
bj.divisors(360)     # (1, 2, 3, 4, 5, 6, 8, 9, 10, ...)
```

## Install

```bash
pip install binjamin
```

## Table of Contents

- [Lattice Geometry](#lattice-geometry)
- [Coordinates](#coordinates)
- [Bin Width Estimation](#bin-width-estimation)
- [Choosing a Method](#choosing-a-method)

## Lattice Geometry

Given analysis windows, binjamin derives the complete measurement space: grain, cbin, horizon, lattice members, prime coordinates. One function, one canonical path.

### Quick start

```python
import binjamin as bj

# From windows alone — grain and cbin derived automatically
geo = bj.lattice([10, 30, 60, 360])
geo.cbin        # 10 — gcd(windows), the materialized resolution
geo.grain       # 1 — latent finer target (zoom potential)
geo.horizon     # 360 — lcm(windows + [cbin])
geo.windows     # (10, 12, 15, 18, 20, 30, 36, 40, 60, 90, 120, 180, 360)
geo.prime_basis # {2: 2, 3: 2} — factorize(horizon // cbin)
geo.members     # all divisors of H that are multiples of cbin
```

### With data

```python
# Estimate grain from inter-event intervals, derive geometry
geo = bj.lattice([256, 1024, 4096, 15360], data=sample_indices)
geo.data_grain  # estimated from data
geo.cbin        # 256 — gcd(windows)
geo.grain       # = data_grain (or override)
```

### Explicit control

```python
# Set grain and cbin independently
geo = bj.lattice([256, 1024, 4096], grain=1, cbin=256)
geo.grain  # 1 — can zoom finer
geo.cbin   # 256 — materialized now

# Override horizon
geo = bj.lattice([10, 30, 60], horizon=720)
```

### LatticeGeometry

Frozen dataclass. The canonical family — a complete measurement space.

| Field | Type | Meaning |
|-------|------|---------|
| `data_grain` | int | Estimated from data (raw cadence) |
| `grain` | int | Latent finer target (>= data_grain) |
| `cbin` | int | Materialized resolution (>= grain, divides all windows) |
| `horizon` | int | lcm(windows + [cbin]) |
| `windows` | tuple | Active domain: Div(H) ∩ [cbin, max(W)] |
| `prime_basis` | dict | Factorization of horizon // cbin |
| `coordinates` | tuple | Prime exponent vector per window |
| `members` | tuple | Full Div(H) — all lattice members |

**Invariant chain:** `data_grain <= grain <= cbin | windows | H`

### Grain estimation

```python
# Estimate data grain from inter-event intervals
g = bj.grain_from_orders(orders)                          # Freedman-Diaconis
g = bj.grain_from_orders(orders, method="gcd_interval")   # exact for regular data

# Suggest finest valid cbin for a window family
cb = bj.suggest_cbin(grain=60, windows=[3600, 86400])     # → 60
```

## Coordinates

Prime exponent coordinate system for the integers.

```python
bj.factorize(360)     # {2: 3, 3: 2, 5: 1}
bj.factorize(1)       # {}
bj.to_int({2: 3, 3: 2, 5: 1})  # 360

bj.divisors(12)       # (1, 2, 3, 4, 6, 12)
bj.lattice_members(360, 10)     # (10, 20, 30, 40, 60, 90, 120, 180, 360)
bj.smallest_divisor_gte(360, 50)  # 60
```

### Vector arithmetic

Coordinate vectors support arithmetic that mirrors integer operations:

```python
bj.vec_add({2: 1}, {3: 1})           # {2: 1, 3: 1}  (2 * 3 = 6)
bj.vec_sub({2: 2, 3: 1}, {2: 1})     # {2: 1, 3: 1}  (12 / 2 = 6)
bj.vec_le({2: 1}, {2: 2, 3: 1})      # True  (2 divides 12)
bj.vec_min({2: 3}, {2: 1, 5: 2})     # {2: 1}  (gcd(8, 50) = 2)
bj.vec_max({2: 3}, {2: 1, 5: 2})     # {2: 3, 5: 2}  (lcm(8, 50) = 200)
```

### Factorization backend

Default: internal 6k±1 wheel trial division (fast up to ~10^7). For larger integers:

```python
bj.set_factorization_backend("sympy")  # requires sympy
bj.set_factorization_backend(my_fn)    # any fn(n) -> dict[int, int]
bj.clear_factorization_cache()         # clear after backend switch
```

## Bin Width Estimation

Every major method in one place. All scalar methods take a 1-D array and return a float.

```python
bj.auto(intervals)               # max(FD, Sturges) — good default
bj.freedman_diaconis(intervals)  # robust, no distributional assumption
bj.scott(intervals)              # assumes normality
bj.knuth(intervals)              # maximum likelihood

edges, counts = bj.bin(data)                          # bin and count
edges, counts = bj.bin(data, method='bayesian_blocks') # variable-width
```

### Scalar methods

| Method | Formula | Best for |
|---|---|---|
| `auto` | max(FD, Sturges) | General default |
| `freedman_diaconis` | 2·IQR·n^(-1/3) | Unknown distribution, outliers |
| `scott` | 3.5·σ·n^(-1/3) | Near-normal data |
| `sturges` | (max−min)/(1+log₂n) | Small, near-normal |
| `rice` | (max−min)/(2·n^(1/3)) | Simple, no assumption |
| `sqrt` | (max−min)/√n | Quick exploratory |
| `doane` | Sturges + skewness | Skewed or multimodal |
| `stone` | Cross-validation | Accuracy over speed |
| `knuth` | Maximum likelihood | Optimal uniform bins |
| `gcd_interval` | GCD of intervals | Integer sequences, regular data |

### Variable-width

| Method | Best for |
|---|---|
| `bayesian_blocks` | Non-stationary event data |

## Choosing a Method

**For bin width:** Start with `auto`. Heavy tails → `freedman_diaconis`. Known spacing → `gcd_interval`. Variable density → `bayesian_blocks`.

**For lattice geometry:** Start with `bj.lattice(windows)`. It handles grain, cbin, horizon, and coordinates automatically. Override `grain` or `cbin` when you know your data's cadence or want specific resolution.

## License

[MIT](LICENSE)
