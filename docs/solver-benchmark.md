<p align="center">
  <img src="assets/trahrhe-horizontal-light.svg#gitlab-light-mode-only" alt="Trahrhe Blitzcrank" width="420">
  <img src="assets/trahrhe-horizontal-dark.svg#gitlab-dark-mode-only" alt="Trahrhe Blitzcrank" width="420">
</p>

# Closed forms: Maxima vs the native solver

In 7.0.0, exact mode (`-n`) no longer runs Maxima. The inverted ranking polynomials
are solved by `lib/trahrhe/solver/` on isl objects, and the generated headers find
the real roots in C (`trahrhe_real_roots`). This page compares that release with
the last commit that still used Maxima.

| | Version | Commit |
|---|---|---|
| **Maxima** | last commit before `feat!: native polynomial root solver` | `14e37ac` (`e8031b3~1`) |
| **7.0.0** | latest release, native solver | `d3f1224` (`v7.0.0`) |

7.0.0 also contains the codegen and domain rewrites. Outside `-n`, the
generation times of both versions are the same (see the `-t0` rows below), so
the `-n` differences come from the solver.

![Generation time and run time of the inversion, Maxima vs 7.0.0](assets/solver-benchmark.svg)

## Summary

- **Generation is 10–93× faster** (9.6× for the 1D `line1`). All 22 `-n` modes of the test suite take
  4.9 s instead of 122 s. The slowest one, `nm3 -t3 -n`, goes from 73 s to 3.5 s.
- **The generated closed forms run 1.4–8× faster.** One full inversion (every
  dimension) costs 80–520 ns instead of 0.2–3.7 µs: 5–8× faster on most
  domains, 2.5–3.9× on `tri3m` and 1.4–1.7× on `rect2`. The only regression
  is `line1`, a 1D domain with a degree-1 ranking: 5–8 ns → 12 ns.
- **Far fewer fallbacks to dichotomic search.** At large parameters, the Maxima
  closed forms of `tri3`, `nm3`, `syr2k` and `longnames` fell back on most
  calls (up to 3 per inversion). 7.0.0 almost never falls back, except on
  `tri3m` with `N = 3`, where both versions fall back on the same 0.17 per
  inversion. In the exhaustive rank checks, fallbacks never go up and drop by
  up to 34× (`nm3 -t0 -n`: 350,500 → 10,261).
- **Both versions are correct.** All 84 rank and tiled checks and every
  large-parameter roundtrip pass with 0 failures. A fallback costs time, not
  correctness.
- **Closed forms do not always beat dichotomy.** In 7.0.0, `-n` is clearly
  faster than the default dichotomic search for `syr2k`, `longnames` and
  `line1` (2–9×). For the other domains, they are about even at large
  parameters, and `-n` is slower at small ones (e.g. `tri3`, N = 1000: 262 ns
  vs 153 ns).
- **The run time of the 7.0.0 closed forms is bimodal.** The same binary runs
  at one of two speeds, depending on the process (e.g. `nmax3`: 160 or
  275 ns). The tables give the median of 5 processes, with the range when it
  is wider than 10%. Dichotomy and the Maxima closed forms are steady. The
  cause has not been investigated.

## Header generation time

Wall time of `trahrhe -q -g -o <file> --domain <domain> <mode>`, median of 3
sequential runs. The domains are those of [test/CMakeLists.txt](../test/CMakeLists.txt).

| Case | Mode | Maxima | 7.0.0 | Speed-up |
|---|---|--:|--:|--:|
| tri3 | `-t0` | 11 ms | 11 ms | 1.0× |
| tri3 | `-t0 -n` | 1.4 s | 15 ms | 93× |
| tri3 | `-t1 -n` | 927 ms | 12 ms | 77× |
| tri3 | `-t2 -n` | 3.6 s | 51 ms | 70× |
| tri3 | `-t3 -n` | 20 s | 649 ms | 30× |
| nmax3 | `-t0` | 12 ms | 12 ms | 1.0× |
| nmax3 | `-t0 -n` | 1.0 s | 17 ms | 61× |
| nmax3 | `-t2 -n` | 787 ms | 28 ms | 28× |
| nmax3 | `-t3 -n` | 2.3 s | 74 ms | 31× |
| nm3 | `-t0` | 25 ms | 25 ms | 1.0× |
| nm3 | `-t0 -n` | 3.6 s | 41 ms | 88× |
| nm3 | `-t2 -n` | 6.3 s | 222 ms | 29× |
| nm3 | `-t3 -n` | 73 s | 3.5 s | 21× |
| syr2k | `-t0` | 8 ms | 8 ms | 1.0× |
| syr2k | `-t0 -n` | 445 ms | 11 ms | 40× |
| syr2k | `-t2 -n` | 902 ms | 24 ms | 38× |
| rect2 | `-t0` | 8 ms | 8 ms | 1.0× |
| rect2 | `-t0 -n` | 191 ms | 10 ms | 19× |
| rect2 | `-t2 -n` | 136 ms | 13 ms | 10× |
| tri3m | `-t0` | 11 ms | 11 ms | 1.0× |
| tri3m | `-t0 -n` | 1.0 s | 15 ms | 67× |
| tri3m | `-t2 -n` | 1.9 s | 45 ms | 42× |
| tri3m | `-t3 -n` | 3.1 s | 194 ms | 16× |
| line1 | `-t0` | 7 ms | 7 ms | 1.0× |
| line1 | `-t0 -n` | 67 ms | 7 ms | 9.6× |
| line1 | `-t1 -n` | 69 ms | 7 ms | 9.9× |
| longnames | `-t0` | 8 ms | 8 ms | 1.0× |
| longnames | `-t0 -n` | 449 ms | 10 ms | 45× |
| longnames | `-t2 -n` | 892 ms | 23 ms | 39× |

## Run time of the generated code

Untiled headers (`-t0`), compiled with `gcc -O2`. The benchmark draws 100,000
random ranks `pc` in `[1, Ehrhart]` for each large parameter set of the
roundtrip tests (`LARGE_PARAM_SETS` in [test/rank/](../test/rank/)). For each
rank, it computes every dimension: `trahrhe_<d0>(pc, …)`, then
`trahrhe_<d1>(pc, x0, …)`, and so on. Each process keeps the best of 5
repetitions. The table reports the median over 5 processes, in ns per full
inversion, with the range over the processes when it is wider than 10%. "Fallbacks / inversion" is how many
times the closed forms gave up and called the dichotomic search, per
inversion. "Dichotomy" is the same 7.0.0 header generated without `-n`.

| Case | Parameters | Points | Maxima `-n` | 7.0.0 `-n` | 7.0.0 dichotomy | Fallbacks / inversion, Maxima → 7.0.0 |
|---|---|--:|--:|--:|--:|--:|
| tri3 | 1000 | 1.67e+08 | 2.0 µs (1.7 µs–2.0 µs) | 262 ns (260 ns–370 ns) | 153 ns | 1.00 → 0.00 |
| tri3 | 100000 | 1.67e+14 | 2.1 µs (1.8 µs–2.1 µs) | 259 ns (258 ns–366 ns) | 252 ns | 1.65 → 0.00 |
| nmax3 | 1000 | 5.00e+08 | 1.4 µs | 273 ns (160 ns–278 ns) | 184 ns | 0.00 → 0.00 |
| nmax3 | 20000 | 4.00e+12 | 1.6 µs | 270 ns (154 ns–272 ns) | 258 ns | 1.00 → 0.00 |
| nm3 | 1000,5000 | 1.67e+08 | 2.9 µs | 364 ns (333 ns–534 ns) | 271 ns | 2.93 → 0.01 |
| nm3 | 15000,20000 | 5.62e+11 | 2.7 µs | 371 ns (342 ns–548 ns) | 369 ns | 3.00 → 0.00 |
| nm3 | 20000,15000 | 1.13e+12 | 3.7 µs | 524 ns (496 ns–592 ns) | 386 ns | 2.00 → 0.00 |
| syr2k | 100000,1 | 5.00e+09 | 574 ns (385 ns–584 ns) | 81 ns | 142 ns | 0.00 → 0.00 |
| syr2k | 10000000,5 | 5.00e+13 | 627 ns (443 ns–633 ns) | 80 ns | 198 ns | 0.74 → 0.00 |
| rect2 | 1000000,999999 | 1.00e+12 | 292 ns | 175 ns | 182 ns | 0.00 → 0.00 |
| rect2 | 1000000000,3 | 3.00e+09 | 292 ns | 176 ns | 136 ns | 0.00 → 0.00 |
| rect2 | 3,1000000000 | 3.00e+09 | 203 ns | 146 ns | 125 ns | 0.00 → 0.00 |
| tri3m | 20000,3000 | 6.00e+11 | 920 ns | 236 ns (129 ns–239 ns) | 218 ns | 0.62 → 0.00 |
| tri3m | 3,1000000000 | 6.00e+09 | 681 ns (650 ns–729 ns) | 272 ns (230 ns–273 ns) | 180 ns | 0.17 → 0.17 |
| line1 | 1000000 | 1.00e+06 | 8 ns (5 ns–8 ns) | 12 ns (12 ns–17 ns) | 47 ns | 0.00 → 0.00 |
| line1 | 1000000000000 | 1.00e+12 | 8 ns (5 ns–8 ns) | 12 ns | 105 ns | 0.00 → 0.00 |
| longnames | 1000000 | 5.00e+11 | 484 ns | 81 ns | 172 ns | 0.69 → 0.00 |
| longnames | 10000000 | 5.00e+13 | 499 ns | 81 ns | 204 ns | 0.74 → 0.00 |

The Maxima closed forms evaluate complex `cpowl`/`csqrtl` expressions in
`long double`, and then often fall back. That is where their time goes.

## Correctness and fallbacks (exhaustive checks)

Every header of both versions was checked with the rank-check programs of
[test/rank/](../test/rank/) (see [rank_check.h](../test/rank/rank_check.h)):
`rank` enumerates the whole domain for small parameters, and `tiled` tiles it as a
user program does. Both versions pass all 84 checks with 0 failures. The table
shows how many calls fell back to the dichotomic search. Modes with no fallbacks
in either version (`syr2k`, `rect2`, `line1`, `longnames`) are omitted.

| Case | Check | Maxima fallbacks | 7.0.0 fallbacks |
|---|---|--:|--:|
| tri3 | rank `-t0 -n` | 223 | 12 |
| tri3 | rank `-t1 -n` | 223 | 12 |
| tri3 | tiled `-t1 -n` | 880 | 50 |
| tri3 | rank `-t2 -n` | 1,467 | 318 |
| tri3 | tiled `-t2 -n` | 3,254 | 196 |
| tri3 | rank `-t3 -n` | 6,970 | 6,319 |
| tri3 | tiled `-t3 -n` | 4,859 | 277 |
| nmax3 | rank `-t0 -n` | 18 | 18 |
| nmax3 | rank `-t2 -n` | 1,453 | 618 |
| nmax3 | tiled `-t2 -n` | 1,090 | 244 |
| nmax3 | rank `-t3 -n` | 24,803 | 5,798 |
| nmax3 | tiled `-t3 -n` | 2,882 | 404 |
| nm3 | rank `-t0 -n` | 350,500 | 10,261 |
| nm3 | rank `-t2 -n` | 496,972 | 67,547 |
| nm3 | tiled `-t2 -n` | 942,458 | 47,906 |
| nm3 | rank `-t3 -n` | 10,304,517 | 3,285,082 |
| nm3 | tiled `-t3 -n` | 1,867,576 | 76,294 |
| tri3m | rank `-t0 -n` | 26 | 26 |
| tri3m | rank `-t2 -n` | 101 | 101 |
| tri3m | tiled `-t2 -n` | 242 | 242 |
| tri3m | rank `-t3 -n` | 4,297 | 1,752 |
| tri3m | tiled `-t3 -n` | 1,240 | 290 |

The fallbacks that remain in 7.0.0 come from the per-piece lexmin (TODO.md,
section 1).

## Setup

- AMD Ryzen 7 2700X (8 cores), Linux, GCC 16.2.0, Maxima 5.49.0, barvinok
  0.41.8, all from the flake's pinned nixpkgs.
- Both versions built with `-DCMAKE_BUILD_TYPE=Release`. The Maxima build runs
  `maxima` from `PATH`, as its Nix wrapper did.
- Generation runs are sequential, one at a time. The rank checks use the test
  suite's `-O1`, and the run-time benchmark uses `-O2`.
- Measured on 2026-12-05. Absolute times depend on the machine; the ratios are
  the point.

## Reproducing

```bash
nix develop
bench/solver/run.sh            # ~15 min, results in build/bench-solver/
```

[bench/solver/run.sh](../bench/solver/run.sh) extracts both versions with
`git archive`, builds them, and runs the phases `build gen check bench chart`
(pass a subset to run only those). `--old`/`--new` pick other refs. The chart
phase rewrites [assets/solver-benchmark.svg](assets/solver-benchmark.svg) and
prints the tables of this page to `build/bench-solver/tables.md`
([bench/solver/chart.py](../bench/solver/chart.py)). The run-time benchmark is
the `RC_BENCH` mode of [test/rank/rank_check.h](../test/rank/rank_check.h).
