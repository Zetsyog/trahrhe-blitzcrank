# TODO

Next steps. Before changing generated code, run the whole test suite
(`ctest -j8` in the `nix develop` shell; see the README).

## 1. Exact closed forms (`-n`) for 3D domains

Since `b2354f7`, `-n` never returns a wrong index: each generated
`trahrhe_x` checks the maxima closed form against the ranking polynomial and
falls back to the dichotomic search when it is wrong or missing. The closed
forms are still often wrong on 3D domains, so `-n` loses its speed advantage
there:

| domain (test) | rank checks | fallbacks |
|---------------|------------:|----------:|
| `nm3 -t3n`    | 275 073     | 74 267    |
| `tri3 -t3n`   | 59 065      | 6 970     |
| `tri3m -t0n`  | 3 847       | 1 642     |

The 2D domains have none (`EXACT_CLOSED_FORM` in `test/CMakeLists.txt`).

Suspected causes, all in `solve_qpolynomial` (`lib/trahrhe/legacy/math.c`):

- the equation is solved per ranking piece, using the lexmin of the inner
  dimensions *within that piece*. That point is not the first point of the
  slice when the slice spans several pieces (off-by-one ranks, e.g.
  `tri3 trahrhe_i(4, N=2)`).
- the choice of the root (`correct_root_rank`) relies on the real part of the
  roots evaluated at a single point. Cardano formulas need a consistent
  cube-root branch.
- some pieces cannot be solved (`nm3`: `trahrhe_k` gets no case at all).

Use `TRAHRHE_FALLBACK` / the fallback count printed by the rank tests to
measure progress. Add a mode to `EXACT_CLOSED_FORM` once it reaches 0.

## 2. Generated headers must not call `exit(1)`

The generated `Ehrhart`, `Ranking`, `Ehrhart_max` and dichotomy functions print
"no corresponding domain" and call `exit(1)` when no case matches. They should
return a sentinel (as `*_closed_form` does with `TRAHRHE_NO_SOLUTION`) or
call an overridable hook. This changes every generated header: review the
golden diff.

## 3. Test coverage

- domains with holes / modulo constraints (rejected by the CLI today), once
  supported
- more parameter values, including large ones, for the rank checks
- a "tiled execution" check: tile the loops with the generated functions and
  check that every point is visited exactly once
- `--gen-header-level` with `-n`

## 4. Performance

- `skew3b -t3` takes more than 10 minutes (not in the test suite)
- valgrind takes minutes per run: only a subset of modes runs under it
  (`MEMCHECK_MODES`), the sanitizer build covers the rest

## 5. CI

The GitLab pipeline (`.gitlab-ci.yml`) has not run yet. On the first
pipeline, check:

- that the `nixos/nix` image tag exists on the runners
- that LeakSanitizer works in their containers (it may need ptrace). If not,
  set `ASAN_OPTIONS=detect_leaks=0` in the `sanitize` job: leaks remain
  checked by the `memcheck` job
- that the local nix cache keeps barvinok between pipelines (it is built from
  source)

The release jobs (`release-tarball`, `release`, see `RELEASING.md`) only run
on `vX.Y.Z` tags and have never run. On the first release, check that the
generic package registry is enabled on gitlab.inria.fr. If it is not, link the
`dist/` job artifacts from the release (`expire_in: never`) instead.
