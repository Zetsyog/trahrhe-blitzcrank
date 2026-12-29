# Dichotomy vs closed form, by domain and size

[bench/inversion/](../bench/inversion/) measures how the cost of inverting a
ranking polynomial grows with the domain, for the two forms that trahrhe
generates: the dichotomic search (default) and the closed form (`-n`).
[solver-benchmark.md](solver-benchmark.md) compares the same forms on the test
domains at a few large sizes, and per tiling level.

```bash
nix develop
bench/inversion/run.py      # ~5 min, on an idle machine -> build/bench-inversion/results.json
nix shell --impure --expr '(builtins.getFlake (toString ./.)).inputs.nixpkgs.legacyPackages.${builtins.currentSystem}.python3.withPackages (p: [ p.matplotlib ])' \
    -c python3 bench/inversion/plot.py      # -> bench/inversion/export/
```

`plot.py` writes `all.pdf`, one PDF per domain, and the plotted values in `data/*.csv`.

On a machine without barvinok, copy `build/bench-inversion/headers/` there and use
`run.py --headers DIR`: it only needs Python, GCC and `taskset`.

## Domains

N goes from 2^4 to 2^20, with T = N/4 for Seidel (the ratio of PolyBench).

| Name | Domain | Forms |
|---|---|---|
| `rect2` | `0<=i<N, 0<=j<N` | both |
| `tri2` | `0<=i<N, 0<=j<=i` | both |
| `tetra3` | `0<=i<N, 0<=j<=i, 0<=k<=j` | both |
| `seidel` | `0<=t<T, 1<=i<=N-2, 1<=j<=N-2` | both |
| `seidel-skewed` | `seidel` after (t, t+i, 2t+i+j) | both |
| `seidel-wavefront` | `seidel` after (2t+i, t+i, 2t+i+j), whose second loop is parallel | dichotomy |

There is no closed form for `seidel-wavefront`: its ranking polynomial has floor
terms (periodic coefficients), which `-n` rejects, with or without parameters.

Each form is measured twice: with symbolic parameters (one header for every size),
and **instantiated**, with the values of N and T written in the domain (one header per size).

## Method

- An inversion recovers every index of a random rank, outermost first
  (`trahrhe_i(pc, ...)`, then `trahrhe_j(pc, i, ...)`...), on untiled headers.
- A process inverts the same 20,000 random ranks 3 times and keeps the fastest pass.
- Every point is measured in 40 processes, one at a time, on one core. Figures show the
  mean and the first and third quartiles; the CSV files also have the median, minimum and maximum.
- Before that, every point is checked: `Ranking` of the result is the rank, all the
  forms give the same points, and no signed integer overflows. A size that fails is left out (none does).
- `fallbacks_per_inversion` in the CSV files counts the closed forms that gave up and
  called the dichotomic search. It is at most 0.09, at N = 16, and vanishes as N grows.

**Why 40 processes and a mean.** The speed of a closed form can change by a factor of about 2
from one process to the next, and is steady within a process. It depends on
the addresses of the program: without address randomization (`setarch -R`), most
builds give the same time at every run. A median jumps between the two speeds.
Dichotomy is not affected.

## Results

Mean ns per inversion:

| Domain | Form | N = 2^4 | 2^10 | 2^16 | 2^20 | Instantiated: 2^4 | 2^10 | 2^16 | 2^20 |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| `rect2` | dichotomy | 25 | 65 | 106 | 132 | 15 | 35 | 58 | 74 |
| `rect2` | closed form | 32 | 32 | 32 | 32 | 27 | 27 | 27 | 27 |
| `tri2` | dichotomy | 31 | 82 | 136 | 166 | 23 | 63 | 110 | 138 |
| `tri2` | closed form | 111 | 101 | 104 | 104 | 77 | 71 | 72 | 73 |
| `tetra3` | dichotomy | 65 | 145 | 236 | 297 | 54 | 114 | 178 | 222 |
| `tetra3` | closed form | 329 | 321 | 326 | 333 | 373 | 217 | 213 | 213 |
| `seidel` | dichotomy | 44 | 122 | 204 | 250 | 29 | 62 | 103 | 131 |
| `seidel` | closed form | 74 | 70 | 70 | 69 | 87 | 54 | 81 | 80 |
| `seidel-skewed` | dichotomy | 47 | 126 | 226 | 281 | 37 | 91 | 147 | 197 |
| `seidel-skewed` | closed form | 116 | 85 | 84 | 85 | 84 | 196 | 61 | 62 |
| `seidel-wavefront` | dichotomy | 110 | 271 | 416 | 507 | 57 | 164 | 263 | 324 |

Smallest N from which the closed form stays faster on average:

| | Symbolic | Instantiated |
|---|--:|--:|
| `rect2` | 2^6 | 2^8 |
| `tri2` | 2^13 | 2^12 |
| `tetra3` | not reached at 2^20 | 2^20 |
| `seidel` | 2^7 | 2^10 |
| `seidel-skewed` | 2^8 | 2^12 |

- **Dichotomy grows like log N**, the closed form does not grow with N.
- **The degree decides.** The rankings of the rectangle and of both Seidel domains have
  degree 1 in each index, so the closed form is cheap and wins early. The triangle needs a square root. The
  tetrahedron needs a cubic root, and dichotomy remains faster on nearly the whole range.
- **Instantiating makes dichotomy 1.2 to 2 times faster.** The closed form usually gains
  too, but less regularly (see below).

A second complete run gives the same crossovers, except `rect2` instantiated (2^9 instead of
2^8). Its means differ from the first by less than 5% for a typical point of each curve, and by 20% at worst (`seidel-skewed`
closed form, instantiated, N = 2^8).

**Steps in the instantiated closed forms are compiler artifacts**, not properties of the
method: `seidel-skewed` is 3 times slower at 2^10 and 2^11 than at 2^12, and `tetra3` slower below 2^8.
For `seidel-skewed`, the generated code of 2^9 and 2^10 only differs by its constants, and with `-O2` instead of
`-O3`, 2^9 is the slow size and 2^10 is not. Each size is a separate program, compiled
differently.

## Setup

AMD Ryzen 7 2700X (boost enabled), GCC 16.2.0, `-march=native -O3`, trahrhe 7.1.0, measured on
2026-12-29. The compiler wrapper of nixpkgs silently drops `-march=native`: `run.py` turns that off.
