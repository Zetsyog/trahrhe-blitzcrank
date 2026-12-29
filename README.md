<p align="center">
  <img src="docs/assets/trahrhe-horizontal-light.svg#gitlab-light-mode-only" alt="Trahrhe Blitzcrank" width="420">
  <img src="docs/assets/trahrhe-horizontal-dark.svg#gitlab-dark-mode-only" alt="Trahrhe Blitzcrank" width="420">
</p>

<p align="center">
  <a href="https://gitlab.inria.fr/crossett/trahrhe-blitzcrank/-/pipelines"><img src="https://gitlab.inria.fr/crossett/trahrhe-blitzcrank/badges/main/pipeline.svg" alt="pipeline status"></a>
</p>

# Trahrhe-blitzcrank

Lightning Fast Inverted ranking Ehrhart polynomial calculator written in C

## Building

Requirements:

- `barvinok`, see [https://barvinok.sourceforge.io/](https://barvinok.sourceforge.io/) (brings `isl`)
- `NTL` and `GMP`
- `cmake`, `pkg-config`, a C23 compiler

With Nix, `nix develop` opens a shell with every dependency (barvinok is built
from source the first time), `nix build` builds the CLI and `nix flake check`
builds it and runs the test suite.

```bash
mkdir build
cd build
cmake ..
cmake --build . -j
# to install
cmake --install . --prefix /your/install/path
```

## Docker

Each release is published as a Docker image (the CLI) in the
GitLab container registry, tagged `X.Y.Z`, `X.Y` and `latest`. The working
directory is `/work`: mount the current directory there to read and write files.

```bash
docker run --rm -v "$PWD:/work" --user "$(id -u):$(id -g)" \
  registry.gitlab.inria.fr/crossett/trahrhe-blitzcrank:latest \
  -d "[N] -> { [i, j] : 0 <= i < N and 0 <= j <= i }" -g -o header.h -t2
```

To build the image locally: `nix build .#dockerImage && docker load < result`.

## CLI usage

```bash
Usage: trahrhe --domain <domain> [options]
    -d, --domain <domain>         Specify the domain using isl format (see isl documentation) (required)
Options:
    -t, --tile, --tile-level <level>  Specify the number of dimension to tile
    -p, --print-results           Print the results in the standard output
    -g, --gen-header              Generate a C header file
    -o, --output <file>           Specify the output file for the header
    --gen-header-level <level>    Only generate the functions of one tiling level (-1: all levels, default)
    -n, --no-dichotomy            Do not use dichotomy search for inversed ranking computation
    -q, --quiet, --silent         Do not print anything
    -v, --verbose                 Also print the debug messages of the library
    --version                     Display the version of the program
    -h, --help                    Display this help message
```

## Example

```bash
trahrhe -d "[NMAX] -> { [t1,t2,t3] : 0 <= t1 <= NMAX-1 and 0 <= t2 <= NMAX-1 and t1 <= t3 <= NMAX-1 and NMAX>=1}" -p

trahrhe -d"[N, M] -> { [i, j, k] : N >= 11 and M >= 101 and 0 <= i < N and i <= j < M and j < k < N }" -g -o header.h -p -t3

trahrhe -d "[NMAX] -> { [t1,t2,t3] : 0 <= t1 <= NMAX-1 and 0 <= t2 <= NMAX-1 and t1 <= t3 <= NMAX-1 and NMAX>=1}" -g -p -t3

trahrhe -d "{[x,y,z]: 0<=x<=2*1000-1 and floord(x+1,2)<=y<=floord(x+2*2600-2,2) and floord(x+1,2)<=z<=floord(x+2*2000-2,2)}" -g -p -t2

trahrhe -d "{[x,y,z]: 0<=x<=floord(3*1000+2600-3,2) and max(ceild(2*x,3),2*x-2*1000+1)<=y<=min(floord(2*x+2*2600-1,3),2*x+1) and ceild(2*x-y,2)<=z<=min(floord(2*x-y+2*2000-1,2),1000+2000-2)}" -g  -t2

# rejected: modulo constraints are not handled (yet)
trahrhe -d "[_PB_TSTEPS,_PB_N]->{[x,y]: 0<=x<=4*_PB_TSTEPS-2 and ceild(x+2,2)<=y<=floord(x+2*_PB_N-4,2) and x%2=0}" -g -p

trahrhe -d "[NMAX] -> { [t1,t2,t3] : 0 <= t1 <= NMAX-1 and 0 <= t2 <= NMAX-1 and t1 <= t3 <= NMAX-1 and NMAX>=1}" -g -p -t2 -n

# syr2k example
trahrhe -d "[_PB_N, _PB_M] -> { [t1, t2] : _PB_M > 0 and t1 < _PB_N and 0 <= t2 <= t1 }" -g -t2 -n

trahrhe -d "[N]->{[i,j,k]: 0<=i<N and 0<=j<=i and 0<=k<=j}" -g -t3 -n

# rectangle, triangle × segment, 4D stencil
trahrhe -d "[N, M] -> { [i, j] : 0 <= i < N and 0 <= j < M }" -t1

trahrhe -d "[N, M] -> { [i, j, k] : 0 <= i < N and 0 <= j <= i and 0 <= k <= M }" -g -t3 -n

trahrhe -d "[_PB_TSTEPS, _PB_N] -> { [t0, t1, t2, t3] : 0 < t0 <= _PB_TSTEPS and 2 + 2t0 <= t1 < _PB_N + 2t0 and 2 + 2t0 <= t2 < _PB_N + 2t0 and 2 + 2t0 <= t3 < _PB_N + 2t0 }"
```

## CMake options

- `-DBARVINOK_PATH=<path>`: Path to the barvinok installation (default: `None`, i.e., use system installation)
- `-DISL_INSTALL_PATH=<path>`: Path to the isl installation (default: `None`, i.e., use system installation)
- `-DBUILD_CLI=OFF`: only build the library (also disables the tests)
- `-DTRAHRHE_BUILD_TESTS=OFF`: do not register the tests
- `-DTRAHRHE_INSTALL=OFF`: do not install the library, headers, CLI and CMake package
- `-DTRAHRHE_SANITIZE=ON`: build everything (and the test programs) with AddressSanitizer and UndefinedBehaviorSanitizer
- `-DTRAHRHE_TEST_MEMCHECK=OFF`: do not add the valgrind tests
- `-DTRAHRHE_ENABLE_CLANG_TIDY=ON`: run clang-tidy (see `.clang-tidy`) while compiling

When trahrhe is a subproject (`add_subdirectory` or `FetchContent`),
`BUILD_CLI`, `TRAHRHE_BUILD_TESTS` and `TRAHRHE_INSTALL` default to `OFF`: only
the library is built.

CMake 3.21 or newer is required. Once installed, use the library from
another CMake project with `find_package(trahrhe 7 REQUIRED)` and
`target_link_libraries(... trahrhe::trahrhe)`.

## Run tests

From the build directory:

```bash
ctest -j8 --output-on-failure          # everything
ctest -j8 -LE memcheck                 # skip the (slower) valgrind runs
ctest -L rank                          # only the rank checks
```

Every test domain is declared once in [test/CMakeLists.txt](test/CMakeLists.txt)
with the modes it runs in (`t2` = `-t2`, `t2n` = `-t2 -n`). The tests come in
several kinds, selectable with `ctest -L <label>`:

- `rank`: the generated header is compiled together with the **real loop nest**
  of the domain ([test/rank/](test/rank/)). At every iteration the loop
  counter (the real rank) is compared to `Ranking(...)`, `trahrhe_<x>(counter)`
  must give back the loop indices, and `Ehrhart(...)` must equal the number of
  iterations. With tiling, every level is checked on many `[lb, ub]` slices,
  together with `<x>_Ehrhart_max`. See [test/rank/rank_check.h](test/rank/rank_check.h).
- `tiled`: the same loop nests, tiled with the generated functions as a user
  program does (`lb = <x>_trahrhe_<x>(t * vol + 1, ...)`, level by level), with
  several tile volumes: every point must be visited exactly once, tiles must
  be contiguous and their sizes within one index width of the volume.
- `roundtrip`: large parameters (Ehrhart up to ~1e14), without enumerating
  the domain: for many ranks `pc`, `trahrhe_<x>(pc, ...)` must give a point of
  the domain whose `Ranking` is `pc`.
- `split`: the rank check against one header per level
  (`--gen-header-level`), all included in the same program.
- `golden`: the `-p` output and the generated header must be byte-identical to
  the reference files in [test/golden/](test/golden/). When a change of output
  is intended, regenerate them and review the diff:
  `TRAHRHE_UPDATE_GOLDEN=1 ctest -L golden && git diff test/golden`
- `error`: invalid inputs must fail with an error code, never crash.
- `cli`: command line options (`--gen-header-level`, ...).
- `api`: the library API ([test/api/test_api.c](test/api/test_api.c)).
- `unit`: internal code, e.g. the root finder copied into the generated
  headers ([test/solver/](test/solver/)).
- `memcheck`: CLI and API under valgrind.

With `-n`, each generated `trahrhe_x` first evaluates the closed form (the
root of the ranking polynomial, see [lib/trahrhe/solver/](lib/trahrhe/solver/)),
checks it exactly against the ranking polynomial and falls back to the
dichotomic search when it is wrong or missing. Define
`TRAHRHE_FALLBACK(name)` before including the header to trace those fallbacks;
the rank tests print their count, and modes listed in `EXACT_CLOSED_FORM` must
have none.

Tests labelled `known-bug` (`RANK_KNOWN_BUGS`) reproduce bugs that are not
fixed yet: they are expected to fail. When one is fixed, ctest reports it as failing: remove it
from the `RANK_KNOWN_BUGS` list of its domain.

To add a domain, write its loop nest in `test/rank/<name>.c` (copy an existing
file), declare it with `trahrhe_test_domain()` and record its golden files.

## Releases

The version is in the `VERSION` file and changes are listed in `CHANGELOG.md`.
The upgrade notes of each version, written by hand, are in
[release-notes/](release-notes/). To make a release, follow
[RELEASING.md](RELEASING.md).

## API documentation

The library computes the Ehrhart, ranking and inverted ranking polynomials of
a domain and generates the header, like the CLI. Include
`<trahrhe/trahrhe.h>` and link with `trahrhe::trahrhe`. See
[docs/api.md](docs/api.md) for a quick start, the concepts (tile level,
dichotomy, ownership, caching), the reference of every function and the
functions of the generated header.

[docs/solver-benchmark.md](docs/solver-benchmark.md) compares exact mode
(`-n`) before and after the native solver replaced Maxima, and against the
default dichotomic search: generation time, run time of the generated code
(untiled and per tiling level) and fallbacks to the dichotomic search.
[docs/inversion-benchmark.md](docs/inversion-benchmark.md) shows how the cost of
both forms grows with the size of 2D, 3D and stencil domains.

## Contributors

- Philippe Clauss
- Marceau Noury
- Clément Rossetti
