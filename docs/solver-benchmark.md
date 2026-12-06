<p align="center">
  <img src="assets/trahrhe-horizontal-light.svg#gitlab-light-mode-only" alt="Trahrhe Blitzcrank" width="420">
  <img src="assets/trahrhe-horizontal-dark.svg#gitlab-dark-mode-only" alt="Trahrhe Blitzcrank" width="420">
</p>

# Closed forms: Maxima vs the native solver

In 7.0.0, exact mode (`-n`) no longer runs Maxima. The inverted ranking polynomials
are solved by `lib/trahrhe/solver/` on isl objects, and the generated headers find
the real roots in C (`trahrhe_real_roots`). This page compares that release with
the last commit that still used Maxima, and, in both versions, exact mode with
the default dichotomic search ([Dichotomy vs exact mode](#dichotomy-vs-exact-mode)).

| | Version | Commit |
|---|---|---|
| **Maxima** | last commit before `feat!: native polynomial root solver` | `14e37ac` (`e8031b3~1`) |
| **7.0.0** | latest release, native solver | `d3f1224` (`v7.0.0`) |

7.0.0 also contains the codegen and domain rewrites. Outside `-n`, both versions
generate headers in the same time and their dichotomic searches run at the same
speed (see the dichotomy columns below), so the `-n` differences come from the
solver.

![Generation time and run time of the inversion, Maxima vs 7.0.0](assets/solver-benchmark.svg)

## Summary

- **Generation is 9–85× faster.** It's 11–85× except for the 1D `line1`
  (9×). All 22 `-n` modes of the test suite take 5.1 s instead of 124 s. The
  slowest one, `nm3 -t3 -n`, goes from 74 s to 3.6 s.
- **The generated closed forms run 1.4–10× faster.** One full inversion (every
  dimension) costs 79–522 ns instead of 0.2–3.8 µs: 6–10× faster on most
  domains, 2.9–6.4× on `tri3m` and 1.4–1.7× on `rect2`. The only regression is
  `line1`, a 1D domain with a degree-1 ranking: 5 ns → 12 ns.
- **Far fewer fallbacks to dichotomic search.** At large parameters, the Maxima
  closed forms of `tri3`, `nm3`, `syr2k` and `longnames` fell back on most
  calls (up to 3 per inversion). 7.0.0 almost never falls back, except on
  `tri3m` with `N = 3`, where both versions fall back on the same 0.17 per
  inversion. In the exhaustive rank checks, fallbacks never go up and drop by
  up to 34× (`nm3 -t0 -n`: 350,500 → 10,261).
- **Both versions are correct.** All 136 rank and tiled checks (with and
  without `-n`) and every large-parameter roundtrip pass with 0 failures. A
  fallback costs time, not correctness.
- **Exact mode vs dichotomy:** with Maxima, `-n` was slower than dichotomy
  almost everywhere. With 7.0.0, it is faster on the 2D domains and on the
  innermost tiling level, and slower on the outer levels of 3D domains.
- **The run time of the 7.0.0 closed forms is bimodal.** The same binary runs
  at one of two speeds, depending on the process (e.g. `nmax3`: 154 or
  274 ns). The tables give the median of 5 processes, with the range when it
  is wider than 10%. Dichotomy and the Maxima closed forms are steady. The
  cause has not been investigated.

## Header generation time

Wall time of `trahrhe -q -g -o <file> --domain <domain> <mode>`, median of 3
sequential runs. The domains are those of [test/CMakeLists.txt](../test/CMakeLists.txt).

| Case | Mode | Maxima | 7.0.0 | Speed-up |
|---|---|--:|--:|--:|
| tri3 | `-t0` | 12 ms | 12 ms | 1.0× |
| tri3 | `-t0 -n` | 1.4 s | 17 ms | 83× |
| tri3 | `-t1 -n` | 959 ms | 14 ms | 68× |
| tri3 | `-t2 -n` | 3.6 s | 52 ms | 70× |
| tri3 | `-t3 -n` | 20 s | 655 ms | 31× |
| nmax3 | `-t0` | 12 ms | 13 ms | 0.9× |
| nmax3 | `-t0 -n` | 1.0 s | 18 ms | 58× |
| nmax3 | `-t2 -n` | 804 ms | 31 ms | 26× |
| nmax3 | `-t3 -n` | 2.4 s | 75 ms | 31× |
| nm3 | `-t0` | 26 ms | 27 ms | 1.0× |
| nm3 | `-t0 -n` | 3.7 s | 43 ms | 85× |
| nm3 | `-t2 -n` | 6.4 s | 227 ms | 28× |
| nm3 | `-t3 -n` | 74 s | 3.6 s | 21× |
| syr2k | `-t0` | 10 ms | 10 ms | 1.0× |
| syr2k | `-t0 -n` | 459 ms | 11 ms | 42× |
| syr2k | `-t2 -n` | 915 ms | 26 ms | 35× |
| rect2 | `-t0` | 9 ms | 9 ms | 1.0× |
| rect2 | `-t0 -n` | 199 ms | 10 ms | 20× |
| rect2 | `-t2 -n` | 148 ms | 14 ms | 11× |
| tri3m | `-t0` | 12 ms | 12 ms | 1.0× |
| tri3m | `-t0 -n` | 1.1 s | 17 ms | 63× |
| tri3m | `-t2 -n` | 2.0 s | 46 ms | 42× |
| tri3m | `-t3 -n` | 3.2 s | 188 ms | 17× |
| line1 | `-t0` | 7 ms | 8 ms | 0.9× |
| line1 | `-t0 -n` | 72 ms | 8 ms | 9.0× |
| line1 | `-t1 -n` | 70 ms | 8 ms | 8.8× |
| longnames | `-t0` | 9 ms | 9 ms | 1.0× |
| longnames | `-t0 -n` | 455 ms | 10 ms | 46× |
| longnames | `-t2 -n` | 925 ms | 23 ms | 40× |

## Run time of the generated code

Untiled headers (`-t0`), compiled with `gcc -O2`. The benchmark draws 100,000
random ranks `pc` in `[1, Ehrhart]` for each large parameter set of the
roundtrip tests (`LARGE_PARAM_SETS` in [test/rank/](../test/rank/)). For each
rank, it computes every dimension: `trahrhe_<d0>(pc, …)`, then
`trahrhe_<d1>(pc, x0, …)`, and so on. Each process keeps the best of 5
repetitions. The table reports the median over 5 processes, in ns per full
inversion, with the range over the processes when it is wider than 10%.
"Fallbacks / inversion" is how many times the closed forms gave up and called
the dichotomic search, per inversion. "Dichotomy" is the same 7.0.0 header
generated without `-n`.

| Case | Parameters | Points | Maxima `-n` | 7.0.0 `-n` | 7.0.0 dichotomy | Fallbacks / inversion, Maxima → 7.0.0 |
|---|---|--:|--:|--:|--:|--:|
| tri3 | 1000 | 1.67e+08 | 1.7 µs (1.7 µs–1.9 µs) | 269 ns (261 ns–373 ns) | 157 ns | 1.00 → 0.00 |
| tri3 | 100000 | 1.67e+14 | 1.8 µs (1.8 µs–2.0 µs) | 264 ns (259 ns–371 ns) | 255 ns | 1.65 → 0.00 |
| nmax3 | 1000 | 5.00e+08 | 1.5 µs (1.4 µs–1.6 µs) | 165 ns (161 ns–283 ns) | 185 ns | 0.00 → 0.00 |
| nmax3 | 20000 | 4.00e+12 | 1.6 µs | 156 ns (154 ns–274 ns) | 263 ns | 1.00 → 0.00 |
| nm3 | 1000,5000 | 1.67e+08 | 2.9 µs | 366 ns (336 ns–518 ns) | 273 ns | 2.93 → 0.01 |
| nm3 | 15000,20000 | 5.62e+11 | 2.8 µs | 379 ns (341 ns–532 ns) | 373 ns | 3.00 → 0.00 |
| nm3 | 20000,15000 | 1.13e+12 | 3.8 µs | 522 ns (492 ns–542 ns) | 389 ns | 2.00 → 0.00 |
| syr2k | 100000,1 | 5.00e+09 | 573 ns (488 ns–620 ns) | 81 ns | 141 ns | 0.00 → 0.00 |
| syr2k | 10000000,5 | 5.00e+13 | 626 ns (548 ns–731 ns) | 79 ns | 196 ns | 0.74 → 0.00 |
| rect2 | 1000000,999999 | 1.00e+12 | 289 ns (239 ns–295 ns) | 174 ns | 181 ns | 0.00 → 0.00 |
| rect2 | 1000000000,3 | 3.00e+09 | 306 ns (242 ns–315 ns) | 175 ns | 135 ns | 0.00 → 0.00 |
| rect2 | 3,1000000000 | 3.00e+09 | 204 ns | 145 ns | 124 ns | 0.00 → 0.00 |
| tri3m | 20000,3000 | 6.00e+11 | 908 ns | 142 ns (127 ns–239 ns) | 216 ns | 0.62 → 0.00 |
| tri3m | 3,1000000000 | 6.00e+09 | 654 ns (642 ns–717 ns) | 227 ns (226 ns–275 ns) | 177 ns | 0.17 → 0.17 |
| line1 | 1000000 | 1.00e+06 | 5 ns (5 ns–8 ns) | 12 ns (12 ns–17 ns) | 47 ns | 0.00 → 0.00 |
| line1 | 1000000000000 | 1.00e+12 | 5 ns (5 ns–8 ns) | 12 ns (12 ns–18 ns) | 104 ns | 0.00 → 0.00 |
| longnames | 1000000 | 5.00e+11 | 512 ns (425 ns–522 ns) | 80 ns | 172 ns | 0.69 → 0.00 |
| longnames | 10000000 | 5.00e+13 | 528 ns (442 ns–539 ns) | 81 ns | 204 ns | 0.74 → 0.00 |

The Maxima closed forms evaluate complex `cpowl`/`csqrtl` expressions in
`long double`, and then often fall back. That is where their time goes.

## Dichotomy vs exact mode

Without `-n`, the generated `trahrhe_*` functions find each index with a
dichotomic search on the ranking polynomial. With `-n`, they evaluate a closed
form, and fall back to that search when no root passes the domain check. The
chart shows the speed-up of `-n` over dichotomy (dichotomy time / `-n` time)
in each version.

![Speed-up of exact mode over dichotomy, Maxima and 7.0.0](assets/dichotomy-vs-exact.svg)

- **With Maxima, `-n` was slower than dichotomy everywhere but `line1`.** A
  full inversion was 1.6–11× slower, and the tiled level functions 1.1–20×
  slower. On `tri3` at every level, and on `nmax3` and `nm3` below the
  outermost level, the closed forms fell back on 88–97% of the calls, so the
  dichotomic search ran anyway after them. Only `line1`, whose ranking has
  degree 1, was faster (9–19×).
- **With 7.0.0, `-n` wins on 2D domains and on the innermost level.**
  - 2D: one full inversion is 1.7–2.5× faster for `syr2k` and `longnames`.
    Tiled, every level is 1.4–2.1× faster except level 0 of `longnames`
    (0.93×). `rect2` untiled is 0.77–1.0×.
  - 3D, tiled (`-t3`): the innermost level is 1.3–1.4× faster. The outermost
    level is 1.8–2.9× slower (0.35–0.57×), and the middle level 1.4–2×
    slower, except `tri3m` (1.3× faster).
  - 3D, untiled: from 1.7× slower (0.58×, `tri3`, N = 1000) to 1.7× faster
    (`nmax3`). This is the range most affected by the bimodal run time.
  - `line1`: 4–9× faster.
- **One 7.0.0 level almost always falls back:** `nmax3`, level `t2`, at 0.94
  fallbacks per call (`-t2` and `-t3`). Every other 7.0.0 level stays at or
  under 0.09.
- **Generation:** dichotomy takes the same time in both versions. 7.0.0 `-n`
  costs 1.0–2.3× the dichotomy time, against 9–142× for Maxima.

### Full inversion (untiled)

Same measurement as [above](#run-time-of-the-generated-code), every large
parameter set.

| Case | Parameters | Maxima dichotomy | Maxima `-n` | Speed-up | 7.0.0 dichotomy | 7.0.0 `-n` | Speed-up |
|---|---|--:|--:|--:|--:|--:|--:|
| tri3 | 1000 | 157 ns | 1.7 µs (1.7 µs–1.9 µs) | 0.09× | 157 ns | 269 ns (261 ns–373 ns) | 0.58× |
| tri3 | 100000 | 256 ns | 1.8 µs (1.8 µs–2.0 µs) | 0.14× | 255 ns | 264 ns (259 ns–371 ns) | 0.96× |
| nmax3 | 1000 | 186 ns | 1.5 µs (1.4 µs–1.6 µs) | 0.12× | 185 ns | 165 ns (161 ns–283 ns) | 1.1× |
| nmax3 | 20000 | 260 ns | 1.6 µs | 0.16× | 263 ns | 156 ns (154 ns–274 ns) | 1.7× |
| nm3 | 1000,5000 | 272 ns | 2.9 µs | 0.10× | 273 ns | 366 ns (336 ns–518 ns) | 0.74× |
| nm3 | 15000,20000 | 370 ns | 2.8 µs | 0.13× | 373 ns | 379 ns (341 ns–532 ns) | 0.98× |
| nm3 | 20000,15000 | 385 ns | 3.8 µs | 0.10× | 389 ns | 522 ns (492 ns–542 ns) | 0.75× |
| syr2k | 100000,1 | 140 ns | 573 ns (488 ns–620 ns) | 0.25× | 141 ns | 81 ns | 1.7× |
| syr2k | 10000000,5 | 197 ns | 626 ns (548 ns–731 ns) | 0.31× | 196 ns | 79 ns | 2.5× |
| rect2 | 1000000,999999 | 181 ns | 289 ns (239 ns–295 ns) | 0.63× | 181 ns | 174 ns | 1.0× |
| rect2 | 1000000000,3 | 134 ns | 306 ns (242 ns–315 ns) | 0.44× | 135 ns | 175 ns | 0.77× |
| rect2 | 3,1000000000 | 123 ns | 204 ns | 0.60× | 124 ns | 145 ns | 0.86× |
| tri3m | 20000,3000 | 219 ns | 908 ns | 0.24× | 216 ns | 142 ns (127 ns–239 ns) | 1.5× |
| tri3m | 3,1000000000 | 181 ns | 654 ns (642 ns–717 ns) | 0.28× | 177 ns | 227 ns (226 ns–275 ns) | 0.78× |
| line1 | 1000000 | 47 ns | 5 ns (5 ns–8 ns) | 8.9× | 47 ns | 12 ns (12 ns–17 ns) | 4.0× |
| line1 | 1000000000000 | 105 ns | 5 ns (5 ns–8 ns) | 19× | 104 ns | 12 ns (12 ns–18 ns) | 8.8× |
| longnames | 1000000 | 172 ns | 512 ns (425 ns–522 ns) | 0.34× | 172 ns | 80 ns | 2.1× |
| longnames | 10000000 | 202 ns | 528 ns (442 ns–539 ns) | 0.38× | 204 ns | 81 ns | 2.5× |

### Tiled level functions

The benchmark tiles the domain as a user program does, at the large parameters
(no enumeration). At each level, inside the box of the enclosing tiles, it
splits the `<d>_Ehrhart` points into 16 tiles, takes a random one, computes its
bounds with `<d>_trahrhe_<d>` (lower: rank `t·vol + 1`; upper: rank
`(t+1)·vol + 1` minus 1, or the last rank), and goes down into it. 20,000 such
paths are drawn per parameter set, and their calls are replayed per level
(best of 5, median of 5 processes, ns per call). The outer levels see few
distinct ranks (level 0: 17 per parameter set), as in a real tiled loop.

The tile bounds are hashed: all 52 series (every domain and tiling, with and
without `-n`, in both versions) give the same bounds. The table shows the
largest parameter set of each domain; "Fallbacks / call" is for `-n`.

| Case | Mode | Level | Maxima dichotomy | Maxima `-n` | Speed-up | Fallbacks / call | 7.0.0 dichotomy | 7.0.0 `-n` | Speed-up | Fallbacks / call |
|---|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| tri3 | `-t1` | 0 (i) | 94 ns | 720 ns (705 ns–788 ns) | 0.13× | 0.97 | 94 ns | 168 ns | 0.56× | 0.00 |
| tri3 | `-t2` | 0 (i) | 88 ns | 716 ns | 0.12× | 0.97 | 88 ns (87 ns–96 ns) | 168 ns (167 ns–261 ns) | 0.52× | 0.00 |
| tri3 | `-t2` | 1 (j) | 137 ns | 1.1 µs (1.0 µs–1.1 µs) | 0.13× | 0.88 | 138 ns | 221 ns | 0.62× | 0.03 |
| tri3 | `-t3` | 0 (i) | 88 ns | 715 ns (704 ns–777 ns) | 0.12× | 0.97 | 96 ns (90 ns–100 ns) | 169 ns | 0.57× | 0.00 |
| tri3 | `-t3` | 1 (j) | 137 ns | 1.1 µs | 0.13× | 0.88 | 140 ns | 207 ns | 0.68× | 0.02 |
| tri3 | `-t3` | 2 (k) | 394 ns | 1.1 µs | 0.36× | 0.97 | 404 ns | 311 ns (303 ns–336 ns) | 1.3× | 0.06 |
| nmax3 | `-t2` | 0 (t1) | 28 ns | 535 ns (516 ns–576 ns) | 0.05× | 0.00 | 28 ns | 81 ns | 0.34× | 0.00 |
| nmax3 | `-t2` | 1 (t2) | 88 ns | 531 ns (485 ns–546 ns) | 0.17× | 0.97 | 87 ns | 122 ns | 0.71× | 0.94 |
| nmax3 | `-t3` | 0 (t1) | 28 ns (28 ns–32 ns) | 526 ns (519 ns–625 ns) | 0.05× | 0.00 | 28 ns | 80 ns (80 ns–115 ns) | 0.35× | 0.00 |
| nmax3 | `-t3` | 1 (t2) | 89 ns | 577 ns (488 ns–591 ns) | 0.15× | 0.97 | 88 ns | 120 ns | 0.74× | 0.94 |
| nmax3 | `-t3` | 2 (t3) | 97 ns | 937 ns (861 ns–1.0 µs) | 0.10× | 0.97 | 96 ns | 76 ns | 1.3× | 0.03 |
| nm3 | `-t2` | 0 (i) | 122 ns | 1.7 µs | 0.07× | 0.00 | 120 ns | 342 ns (296 ns–346 ns) | 0.35× | 0.00 |
| nm3 | `-t2` | 1 (j) | 158 ns | 2.4 µs | 0.07× | 0.88 | 157 ns | 203 ns | 0.77× | 0.00 |
| nm3 | `-t3` | 0 (i) | 131 ns | 1.7 µs | 0.08× | 0.00 | 130 ns | 247 ns (231 ns–259 ns) | 0.53× | 0.00 |
| nm3 | `-t3` | 1 (j) | 163 ns | 2.3 µs | 0.07× | 0.89 | 160 ns | 315 ns | 0.51× | 0.00 |
| nm3 | `-t3` | 2 (k) | 264 ns | 1.7 µs | 0.15× | 0.94 | 274 ns | 195 ns | 1.4× | 0.06 |
| syr2k | `-t2` | 0 (t1) | 111 ns | 127 ns (124 ns–216 ns) | 0.87× | 0.00 | 110 ns | 53 ns | 2.1× | 0.00 |
| syr2k | `-t2` | 1 (t2) | 109 ns | 208 ns (162 ns–216 ns) | 0.52× | 0.03 | 113 ns | 57 ns (57 ns–65 ns) | 2.0× | 0.00 |
| rect2 | `-t2` | 0 (i) | 40 ns | 116 ns | 0.35× | 0.00 | 40 ns (38 ns–45 ns) | 29 ns (29 ns–38 ns) | 1.4× | 0.00 |
| rect2 | `-t2` | 1 (j) | 62 ns | 120 ns (118 ns–163 ns) | 0.52× | 0.00 | 62 ns | 32 ns (32 ns–43 ns) | 1.9× | 0.00 |
| tri3m | `-t2` | 0 (i) | 31 ns | 257 ns (252 ns–297 ns) | 0.12× | 0.00 | 31 ns (31 ns–34 ns) | 60 ns | 0.52× | 0.00 |
| tri3m | `-t2` | 1 (j) | 120 ns | 208 ns | 0.58× | 0.09 | 119 ns | 81 ns (78 ns–107 ns) | 1.5× | 0.09 |
| tri3m | `-t3` | 0 (i) | 35 ns (34 ns–38 ns) | 254 ns (250 ns–344 ns) | 0.14× | 0.00 | 35 ns | 62 ns (59 ns–75 ns) | 0.56× | 0.00 |
| tri3m | `-t3` | 1 (j) | 120 ns | 198 ns | 0.61× | 0.09 | 119 ns | 94 ns (85 ns–108 ns) | 1.3× | 0.09 |
| tri3m | `-t3` | 2 (k) | 142 ns | 388 ns | 0.37× | 0.97 | 142 ns | 110 ns | 1.3× | 0.00 |
| line1 | `-t1` | 0 (i) | 105 ns | 8 ns (6 ns–8 ns) | 14× | 0.00 | 105 ns | 12 ns (12 ns–17 ns) | 8.5× | 0.00 |
| longnames | `-t2` | 0 (very_long_iterator_a) | 48 ns | 127 ns | 0.38× | 0.00 | 49 ns | 53 ns (52 ns–57 ns) | 0.93× | 0.00 |
| longnames | `-t2` | 1 (very_long_iterator_b) | 105 ns | 167 ns | 0.63× | 0.03 | 96 ns | 55 ns | 1.8× | 0.00 |

### Generation time

Median of 3 runs, as in [Header generation time](#header-generation-time).

| Case | Tiling | Maxima dichotomy | Maxima `-n` | 7.0.0 dichotomy | 7.0.0 `-n` |
|---|---|--:|--:|--:|--:|
| tri3 | `-t0` | 12 ms | 1.4 s | 12 ms | 17 ms |
| tri3 | `-t1` | 11 ms | 959 ms | 13 ms | 14 ms |
| tri3 | `-t2` | 31 ms | 3.6 s | 31 ms | 52 ms |
| tri3 | `-t3` | 288 ms | 20 s | 284 ms | 655 ms |
| nmax3 | `-t0` | 12 ms | 1.0 s | 13 ms | 18 ms |
| nmax3 | `-t2` | 23 ms | 804 ms | 22 ms | 31 ms |
| nmax3 | `-t3` | 57 ms | 2.4 s | 55 ms | 75 ms |
| nm3 | `-t0` | 26 ms | 3.7 s | 27 ms | 43 ms |
| nm3 | `-t2` | 184 ms | 6.4 s | 179 ms | 227 ms |
| nm3 | `-t3` | 2.1 s | 74 s | 2.1 s | 3.6 s |
| syr2k | `-t0` | 10 ms | 459 ms | 10 ms | 11 ms |
| syr2k | `-t2` | 17 ms | 915 ms | 17 ms | 26 ms |
| rect2 | `-t0` | 9 ms | 199 ms | 9 ms | 10 ms |
| rect2 | `-t2` | 12 ms | 148 ms | 11 ms | 14 ms |
| tri3m | `-t0` | 12 ms | 1.1 s | 12 ms | 17 ms |
| tri3m | `-t2` | 25 ms | 2.0 s | 27 ms | 46 ms |
| tri3m | `-t3` | 96 ms | 3.2 s | 91 ms | 188 ms |
| line1 | `-t0` | 7 ms | 72 ms | 8 ms | 8 ms |
| line1 | `-t1` | 8 ms | 70 ms | 8 ms | 8 ms |
| longnames | `-t0` | 9 ms | 455 ms | 9 ms | 10 ms |
| longnames | `-t2` | 16 ms | 925 ms | 15 ms | 23 ms |

## Correctness and fallbacks (exhaustive checks)

Every header of both versions, with and without `-n`, was checked with the
rank-check programs of [test/rank/](../test/rank/) (see
[rank_check.h](../test/rank/rank_check.h)): `rank` enumerates the whole domain
for small parameters, and `tiled` tiles it as a user program does. Both
versions pass all 136 checks with 0 failures. The table shows how many calls
fell back to the dichotomic search. Modes with no fallbacks in either version
(`syr2k`, `rect2`, `line1`, `longnames`) are omitted.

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

The fallbacks that remain in 7.0.0 come from the per-piece lexmin
([issue #1](https://gitlab.inria.fr/crossett/trahrhe-blitzcrank/-/issues/1)).

## Setup

- AMD Ryzen 7 2700X (8 cores), Linux, GCC 16.2.0, Maxima 5.49.0, barvinok
  0.41.8, all from the flake's pinned nixpkgs.
- Both versions built with `-DCMAKE_BUILD_TYPE=Release`. The Maxima build runs
  `maxima` from `PATH`, as its Nix wrapper did.
- Generation runs are sequential, one at a time. The rank checks use the test
  suite's `-O1`, and the run-time benchmarks use `-O2`.
- Measured on 2026-12-05. Absolute times depend on the machine; the ratios are
  the point.

## Reproducing

```bash
nix develop
bench/solver/run.sh            # ~30 min, results in build/bench-solver/
```

[bench/solver/run.sh](../bench/solver/run.sh) extracts both versions with
`git archive`, builds them, and runs the phases `build gen check bench chart`
(pass a subset to run only those). `--old`/`--new` pick other refs. The chart
phase rewrites [assets/solver-benchmark.svg](assets/solver-benchmark.svg) and
[assets/dichotomy-vs-exact.svg](assets/dichotomy-vs-exact.svg), and prints the
tables of this page to `build/bench-solver/tables.md`
([bench/solver/chart.py](../bench/solver/chart.py)). The run-time benchmarks
are the `RC_BENCH` modes of [test/rank/rank_check.h](../test/rank/rank_check.h).
