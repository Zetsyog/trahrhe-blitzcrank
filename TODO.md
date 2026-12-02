# TODO

Next steps. Before changing generated code, run the whole test suite
(`ctest -j8` in the `nix develop` shell; see the README).

## 1. Exact closed forms (`-n`) for 3D domains

Since `b2354f7`, `-n` never returns a wrong index: each generated
`trahrhe_x` checks its closed form against the ranking polynomial and
falls back to the dichotomic search when it is wrong or missing. Since the
native solver (`lib/trahrhe/solver/`, which replaced maxima) the root is
chosen at runtime, but the closed forms are still often wrong on 3D domains,
so `-n` loses part of its speed advantage there:

| domain (test) | rank checks | fallbacks (maxima) | fallbacks (now) |
|---------------|------------:|-------------------:|----------------:|
| `nm3 -t0n`    | 3 847       | 1 642              | 291             |
| `nm3 -t3n`    | 275 073     | 74 267             | 34 989          |
| `nmax3 -t3n`  | 65 062      | 24 803             | 5 798           |
| `tri3 -t0n`   | 949         | 223                | 12              |
| `tri3 -t3n`   | 59 065      | 6 970              | 6 319           |
| `tri3m -t3n`  | 21 654      | 4 289              | 1 744           |

The 2D domains have none (`EXACT_CLOSED_FORM` in `test/CMakeLists.txt`).

Remaining cause, in `trahrhe_solve_piece` (`lib/trahrhe/solver/solve.c`):
the equation is solved per ranking piece, using the lexmin of the inner
dimensions *within that piece*. That point is not the first point of the
slice when the slice spans several pieces. E.g. `tri3 -t0n`, `trahrhe_i` at
the first rank of `i`: the piece `j > 0` matches the rank range but its
polynomial is the rank of `(i, 1, 0)`, so it returns `i - 1`, which passes
the domain check. Also, a lexmin that is itself piecewise only keeps its
last piece, and the guard of a closed form uses only the first piece of its
`rank_min` / `rank_max` (`rank_bound_to_c` in
`lib/trahrhe/codegen/inverse.c`).

Use `TRAHRHE_FALLBACK` / the fallback count printed by the rank tests to
measure progress. Add a mode to `EXACT_CLOSED_FORM` once it reaches 0.

## 2. Generated headers must not call `exit(1)`

The generated `Ehrhart`, `Ranking`, `Ehrhart_max` and dichotomy functions print
"no corresponding domain" and call `exit(1)` when no case matches. They should
return a sentinel (as `*_closed_form` does with `TRAHRHE_NO_SOLUTION`) or
call an overridable hook. This changes every generated header: review the
golden diff. The code is emitted in one place, `emit_no_domain` in
`lib/trahrhe/codegen/pw.c`.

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

## 6. Investigate the "cranking" way of computing ranking polynomials

"Easy Counting and Ranking for Simple Loops" (A. Ketterlin, Université de
Strasbourg, CC BY 4.0): <https://inria.hal.science/hal-04922024v1/document>.
The paper includes the source of `cranking.py`, its reference implementation
(not kept in this repo). It computes the counting and ranking polynomials of loop nests (and the
unranking) in a binomial basis, with finite differences/interpolation instead
of Ehrhart polynomials from barvinok.

To investigate:

- what it covers (affine/polynomial bounds, sequences of loops, parameters)
  and what it cannot do compared with the isl/barvinok path (non-convex
  domains, `max`/`min` bounds, existentials, piecewise results)
- whether it gives the same ranking polynomials as the current pipeline (run
  it on the test domains with `-v` and compare the ranks)
- cost: polynomial size and computation time on the 3D domains, `skew3b -t3`
  (see 4.), many parameters
- its ghost-loop validation (`provably_false`): could it replace or check our
  handling of empty loops?
- its unranking (`unisolve`, binary search on the polynomial in the binomial
  basis) vs. our closed forms and fallback dichotomy (see 1.)
- licensing: CC BY 4.0, so attribution is needed if any code is ported

## 7. ~~Rewrite `lib/trahrhe/legacy/`~~ (done)

The legacy sources were kept as-is because they worked, then rewritten, one
branch per step. Each step must keep the rank checks passing
and the goldens unchanged (or reviewed when a change of output is intended).

Recurring problems:

- isl objects are printed and parsed back as text (`strtok_r` on `?`/`:`,
  `[`…`]`, "take the last piece" of a conditional lexmin, constraints added
  through `isl_basic_set_read_from_str`). This depends on isl's printer format
  and silently drops pieces. Use `foreach_piece`, `foreach_term`, `substitute`
  and `add_constraint` instead.
- unnamed param-index arithmetic (`orig_nb_param + dimension (+1)`) around
  every `move_dims`/`project_out`
- hand-sized buffers (`strlen(...) + 16`), `sprintf`, many separate cleanup
  paths
- duplication (argument lists, "no corresponding domain" code, Ehrhart/Ranking
  variants), magic `function_type == 1 || 3`

Steps:

1. ~~**Solver**~~ (done in `feat/native-roots`): `solve_qpolynomial`, Maxima and
   Maxima2Cfloat are replaced by `lib/trahrhe/solver/`, which finds the roots
   of the univariate polynomial in C and chooses the root at runtime.
2. ~~**Codegen**~~ (done in `refactor/codegen`): `lib/trahrhe/codegen/`
   emits every piece from isl objects (`foreach_piece`, the AST of a pw_aff)
   instead of splitting the printed text, and `Ehrhart_max` restricts the
   bands with isl instead of renaming `ub` in the text and parsing it back.
   The generated code is then reformatted (tabs, `else if` chains).
   `unit-codegen` tests the piece printers on hand-written isl objects
   (`exists` conditions, universe, no piece), and `header-warnings-*`
   compiles every golden header with `-Wall -Wextra -Werror`.
3. ~~**Domain transformations**~~ (done in `refactor/domain`):
   `lib/trahrhe/domain/` builds the ranking and tiling domains with isl
   (`isl_pw_aff_ge_set` for the tile bounds, `move_dims` for the inverted
   dimension) instead of appending text to the printed set, which bounded the
   tiles on the last disjunct only (skew3b: tiles with `lbx < 0`). The param
   layout is named (`trahrhe_tiling_param_pos`). `unit-domain` compares the
   results with sets written from the definition, including non-convex
   domains. `legacy/` is removed.
