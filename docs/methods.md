# Bin Width Estimation Methods

Every major bin width estimation method in one place. All scalar methods take a 1-D array-like and return a float.

## Usage

```python
import binjamin as bj

bj.auto(intervals)                # good default
bj.freedman_diaconis(intervals)   # robust
edges, counts = bj.bin(data)      # estimate + bin in one call
```

## Choosing a method

**Start with `auto`.** Then:

- Heavy tails or outliers → `freedman_diaconis`
- Known near-normal → `scott`
- Skewed data → `doane`
- Event rate changes over time → `bayesian_blocks`
- Integer sequence with known spacing → `gcd_interval`
- Need provably optimal, willing to wait → `knuth` or `stone`

## Scalar methods

### auto

```
h = max(freedman_diaconis, sturges)
```

Takes the larger of the two, favoring fewer wider bins. Good general default. Numpy's default rule.

### freedman_diaconis

```
h = 2 · IQR · n^(-1/3)
```

Robust to outliers. No distributional assumption. Best general-purpose method for unknown distributions. Preferred default for inter-event intervals. Falls back to `scott` when IQR is zero.

### scott

```
h = 3.5 · σ · n^(-1/3)
```

Optimal for normally distributed data. Sensitive to outliers (uses standard deviation).

### sturges

```
k = 1 + log₂(n) bins,  h = (max - min) / k
```

Assumes normality. Underbins for large n (n > 200). Fast, simple, adequate for small datasets.

### rice

```
k = 2 · n^(1/3) bins,  h = (max - min) / k
```

No assumption. More bins than Sturges for large n.

### sqrt

```
k = √n bins,  h = (max - min) / √n
```

Simplest rule. No theoretical basis. Adequate for quick exploratory work.

### doane

```
k = 1 + log₂(n) + log₂(1 + |g₁| · √(n(n+2)/(6(n-2))))
```

Sturges adjusted for skewness (g₁ = sample skewness). Better than Sturges for skewed or multimodal data.

### stone

Leave-one-out cross-validation (Stone 1984). Minimizes integrated squared error. Slower (O(n log n)) but makes no assumption and adapts to multimodal data.

### knuth

Maximum likelihood (Knuth 2006). Maximizes posterior probability of piecewise-constant histogram. Optimal for uniform bins.

### gcd_interval

```
h = gcd(all positive intervals)
```

Lattice-native: the result divides every observed gap exactly. Brittle — one irregular gap produces a pathologically small result. Best for clean, regular data or integer sequences.

## Variable-width

### bayesian_blocks

Dynamic programming (Scargle et al. 2013). Partitions data into blocks of constant event rate. Wide bins where sparse, narrow where dense.

```python
edges = bj.bayesian_blocks(event_times, p0=0.05)
# p0: false-positive rate for change points (lower = fewer blocks)
```

## The bin function

One-call interface: estimate width, construct edges, count observations.

```python
edges, counts = bj.bin(data)                            # auto method
edges, counts = bj.bin(data, method='freedman_diaconis')
edges, counts = bj.bin(data, method='bayesian_blocks', p0=0.02)
```
