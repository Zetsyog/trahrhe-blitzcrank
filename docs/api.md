<p align="center">
  <img src="assets/trahrhe-horizontal-light.svg#gitlab-light-mode-only" alt="Trahrhe Blitzcrank" width="420">
  <img src="assets/trahrhe-horizontal-dark.svg#gitlab-dark-mode-only" alt="Trahrhe Blitzcrank" width="420">
</p>

# Library API

The `trahrhe` library computes, for a parametric polyhedral domain (the
iteration domain of a loop nest):

- its **Ehrhart polynomial**: the number of integer points, as a function of
  the parameters;
- its **ranking polynomial**: the rank of a point in lexicographic order;
- the **inverse of the ranking polynomial** ("trahrhe expressions"): from a
  rank, recover the index of each dimension;

and generates a C header that evaluates all three at run time. The CLI
(`trahrhe`) is a thin wrapper around this API ([cli/main.c](../cli/main.c)).

Everything is declared in a single header, `<trahrhe/trahrhe.h>`. The
polynomials and sets are [isl](https://libisl.sourceforge.io/) objects, so
using the API means using a bit of isl too.

- [Building against the library](#building-against-the-library)
- [Quick start](#quick-start)
- [Concepts](#concepts)
- [Reference](#reference)
- [The generated header](#the-generated-header)

## Building against the library

The library is static and depends on barvinok (with isl, NTL and GMP). The
exported CMake target carries these dependencies:

```cmake
find_package(trahrhe 7 REQUIRED)
target_link_libraries(my_target PRIVATE trahrhe::trahrhe)
```

Point CMake at the install prefix with `-DCMAKE_PREFIX_PATH=<prefix>`. The
library can also be used as a subproject (`add_subdirectory` or
`FetchContent`): the target is the same, and only the library is built. A
parent project may define `barvinok::barvinok` itself before adding trahrhe.

## Quick start

```c
#include <stdio.h>
#include <stdlib.h>

#include <isl/polynomial.h>
#include <trahrhe/trahrhe.h>

int main(void) {
    trahrhe_context_t *ctx = trahrhe_context_alloc();
    if (ctx == NULL) {
        return EXIT_FAILURE;
    }

    /* the iteration domain of a triangular loop nest */
    if (trahrhe_context_parse_input_domain(
            ctx, "[N] -> { [i, j] : 0 <= i < N and 0 <= j <= i }") != 0) {
        trahrhe_context_free(ctx);
        return EXIT_FAILURE;
    }

    /* number of iterations, as a function of N */
    size_t n = 0;
    isl_pw_qpolynomial **ehrhart = trahrhe_get_ehrhart_polynomials(ctx, &n);
    if (ehrhart == NULL) {
        trahrhe_context_free(ctx);
        return EXIT_FAILURE;
    }
    trahrhe_print_polynomial(stdout, ehrhart[0], TRAHRHE_POLYNOMIAL_EHRHART);

    /* C functions to invert the ranking: Ehrhart, Ranking, trahrhe_i, ... */
    trahrhe_expr_list_t *exprs = trahrhe_get_inverted_polynomials_expr(ctx);
    int rc = trahrhe_generate_header(ctx, stdout, exprs);

    trahrhe_expr_list_free(exprs); /* before the context */
    trahrhe_context_free(ctx);
    return rc == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
```

The generated header then replaces the loop nest by a single loop over the
ranks, which is easy to split between threads:

```c
#include "tri.h" /* the header generated above */

long total = Ehrhart(N);
for (long pc = 1; pc <= total; pc++) {
    long i = trahrhe_i(pc, N);
    long j = trahrhe_j(pc, i, N);
    /* body of the loop nest, at (i, j) */
}
```

## Concepts

### Context

Every call goes through a `trahrhe_context_t`. It holds:

- the settings: input domain, tile level, dichotomy, header level, verbosity;
- an `isl_ctx`, created with the context. Every isl object passed to or
  returned by the context belongs to it
  (`trahrhe_context_get_isl_ctx()`);
- the results computed so far.

An `isl_ctx` is not thread-safe: use one trahrhe context per thread.

### Input domain

The domain is an isl set, written in isl syntax, for example
`[N, M] -> { [i, j] : 0 <= i < N and 0 <= j < M }`. Parameters (`N`, `M`)
are the symbolic bounds, and set dimensions (`i`, `j`) are the loop indices,
outermost first. The dimension names become the names of the generated
functions (`trahrhe_i`, ...) and their arguments.

Domains with modulo constraints (`x % 2 = 0`) or holes are not supported.

### Ranks

The rank of a point is its position in the lexicographic order of the
domain, **starting at 1**. For the domain above, `Ranking(0, 0, N, M) == 1` and
`Ranking(N-1, M-1, N, M) == Ehrhart(N, M)`.

### Tile level

The tile level `T` (default 0) is the number of outer dimensions to invert
for tiling. It must not exceed the number of dimensions of the domain.

- `T = 0`: one Ehrhart and one ranking polynomial for the whole domain, and
  one inverse per dimension.
- `T >= 1`: there are `T` levels. Level 0 is the outermost dimension over the
  whole domain. Level `L` (1 to `T-1`) is dimension `L` over a **slice** of
  the domain, in which every enclosing dimension `d < L` is bounded by
  `[lb_d, ub_d]`. Its points are ranked with dimension `L` outermost, then
  the other dimensions in their original order. Each level has its own
  Ehrhart polynomial, ranking polynomial and inverse, and inverts only its
  own dimension.

The getters return `max(1, T)` polynomials: entry `L` is level `L`.

### Dichotomy or exact closed forms

The inverse of the ranking polynomial can be computed in two ways:

- **dichotomy** (default, `trahrhe_context_use_dichotomy(ctx, true)`): the
  generated `trahrhe_<x>` functions run a binary search on the generated
  `Ranking` function. Nothing is solved at generation time.
- **exact** (`false`, CLI option `-n`): on each piece of the ranking
  polynomial, the library writes the rank of the first point where the
  dimension takes the value `x` as a polynomial in `x` (degree up to 4).
  The generated functions find the real roots of `polynomial(x) = pc` in
  closed form (quadratic formula, Cardano, Ferrari), keep the one that lies
  in the domain, check it exactly against the ranking polynomial, and fall
  back to the binary search when the closed form is wrong or missing. The result is the same as with dichotomy, and
  faster when the closed form is right (often not yet the case on 3D
  domains, see [issue #1](https://gitlab.inria.fr/crossett/trahrhe-blitzcrank/-/issues/1)).

Solving can fail, for example when the ranking polynomial has periodic
coefficients. `trahrhe_get_inverted_polynomials_expr()` then returns `NULL`,
and the context remains usable with dichotomy.

### Lazy computation and invalidation

Results are computed on the first call that needs them and cached in the
context. The second call returns the same arrays.

Changing the input domain, the tile level, or the dichotomy setting **frees**
the cached results. Arrays returned before the change become dangling
pointers: call the getter again. Changing the verbosity or the header level
does not discard anything.

Expression lists (`trahrhe_expr_list_t`) belong to the caller and are never
invalidated, but they describe the settings they were computed with. After a
change, compute a new list before generating a header.

### Ownership

The prototypes use isl's annotations:

| Annotation    | Meaning |
|---------------|---------|
| `__isl_take`  | the function takes ownership of the argument: do not use or free it afterwards |
| `__isl_give`  | the caller owns the result and frees it (`isl_set_free`, `isl_pw_qpolynomial_free`) |
| `__isl_keep`  | the result is owned by the context: do not free it, and do not use it after the context changes or is freed |

`trahrhe_expr_list_t` lists are freed with `trahrhe_expr_list_free()`,
**before** the context: they hold isl objects of its `isl_ctx`.

### Errors and logging

Functions report errors through their return value (`NULL`, `-1`, a length of
0) and log a message on `stderr`, prefixed with `[trahrhe]`, according to the
verbosity of the context:

| Constant                    | Value | Messages |
|-----------------------------|------:|----------|
| `TRAHRHE_VERBOSITY_NONE`    | 0     | none |
| `TRAHRHE_VERBOSITY_ERROR`   | 1     | errors |
| `TRAHRHE_VERBOSITY_WARNING` | 2     | errors and warnings (default, `TRAHRHE_VERBOSITY_DEFAULT`) |
| `TRAHRHE_VERBOSITY_INFO`    | 3     | + information |
| `TRAHRHE_VERBOSITY_DEBUG`   | 4     | + debug |
| `TRAHRHE_VERBOSITY_ALL`     | 1000  | everything |

isl may also print its own error messages. Like isl, the library terminates
the program only when memory allocation fails.

Most functions accept `NULL` arguments and return an error. The getters
`trahrhe_context_get_verbosity`, `_get_tile_level`, `_get_use_dichotomy`,
`_get_gen_header_level`, `_get_input_domain` and `_get_isl_ctx` require a
non-`NULL` context.

## Reference

### Context

#### `trahrhe_context_alloc`

```c
trahrhe_context_t *trahrhe_context_alloc(void);
```

Creates a context with default settings: no input domain, tile level 0,
dichotomy enabled, header level -1, verbosity `TRAHRHE_VERBOSITY_DEFAULT`.
Returns `NULL` if out of memory.

#### `trahrhe_context_free`

```c
void trahrhe_context_free(trahrhe_context_t *context);
```

Frees the context, its cached results, its input domain and its `isl_ctx`.
Free the expression lists computed with it first. `NULL` is accepted.

#### `trahrhe_context_set_verbosity` / `trahrhe_context_get_verbosity`

```c
void trahrhe_context_set_verbosity(trahrhe_context_t *context, int verbosity);
int trahrhe_context_get_verbosity(trahrhe_context_t *context);
```

Level of the messages printed by the library, see
[Errors and logging](#errors-and-logging).

#### `trahrhe_context_set_tile_level` / `trahrhe_context_get_tile_level`

```c
void trahrhe_context_set_tile_level(trahrhe_context_t *context, size_t level);
size_t trahrhe_context_get_tile_level(trahrhe_context_t *context);
```

Number of tiling levels, see [Tile level](#tile-level). A different value
discards the cached results. A value greater than the number of dimensions
is accepted here, but the computations then fail.

#### `trahrhe_context_use_dichotomy` / `trahrhe_context_get_use_dichotomy`

```c
void trahrhe_context_use_dichotomy(trahrhe_context_t *context, bool use_dichotomy);
bool trahrhe_context_get_use_dichotomy(trahrhe_context_t *context);
```

`true` (default) for a binary search, `false` for exact closed forms. See
[Dichotomy or exact closed forms](#dichotomy-or-exact-closed-forms). A
different value discards the cached results.

#### `trahrhe_context_parse_input_domain`

```c
int trahrhe_context_parse_input_domain(trahrhe_context_t *context,
                                       const char *domain_str);
```

Parses `domain_str` (isl syntax) and makes it the input domain. Returns 0, or
-1 if the string cannot be parsed. On error, the previous domain and its
results are kept.

#### `trahrhe_context_set_input_domain`

```c
void trahrhe_context_set_input_domain(trahrhe_context_t *context,
                                      __isl_take isl_set *domain);
```

Sets an input domain built with isl. The set must belong to
`trahrhe_context_get_isl_ctx(context)`. The context takes ownership of it,
and frees it if `context` is `NULL`. Discards the cached results.

#### `trahrhe_context_get_input_domain`

```c
__isl_give isl_set *trahrhe_context_get_input_domain(trahrhe_context_t *context);
```

Returns a copy of the input domain, which the caller frees, or `NULL` (with a
warning) if no domain is set.

#### `trahrhe_context_get_isl_ctx`

```c
__isl_keep isl_ctx *trahrhe_context_get_isl_ctx(trahrhe_context_t *context);
```

The `isl_ctx` of the context, to build or evaluate isl objects. Do not free
it.

#### `trahrhe_context_set_gen_header_level` / `trahrhe_context_get_gen_header_level`

```c
void trahrhe_context_set_gen_header_level(trahrhe_context_t *context,
                                          int gen_header_level);
int trahrhe_context_get_gen_header_level(trahrhe_context_t *context);
```

Restricts `trahrhe_generate_header()` to one tiling level, to split the
functions between several headers:

- `-1` (default): every level;
- `0`: level 0 only;
- `1` to `T-1`: that level only.

It only applies when the tile level is at least 1. A value greater than the
number of dimensions makes `trahrhe_generate_header()` fail.

### Computations

#### `trahrhe_get_ehrhart_polynomials`

```c
__isl_keep isl_pw_qpolynomial **
trahrhe_get_ehrhart_polynomials(trahrhe_context_t *context, size_t *len);
```

Returns the `max(1, T)` Ehrhart polynomials and stores their number in
`*len`. Entry 0 counts the points of the whole domain, as a function of the
parameters. Entry `L >= 1` counts the points of a level `L` slice, as a
function of the parameters and of the bounds `lb_d`, `ub_d` of the enclosing
dimensions.

Returns `NULL` and sets `*len` to 0 on error: no input domain, a domain
without dimensions, a tile level greater than the number of dimensions, or a
failed computation. The array and its polynomials belong to the context.

To evaluate a polynomial for given parameter values:

```c
isl_ctx *ictx = trahrhe_context_get_isl_ctx(ctx);
isl_set *params = isl_set_read_from_str(ictx, "[N] -> { : N = 10 }");
isl_val *v = isl_pw_qpolynomial_eval(isl_pw_qpolynomial_copy(ehrhart[0]),
                                     isl_set_sample_point(params));
long count = isl_val_get_num_si(v);
isl_val_free(v);
```

#### `trahrhe_get_ranking_polynomials`

```c
__isl_keep isl_pw_qpolynomial **
trahrhe_get_ranking_polynomials(trahrhe_context_t *context, size_t *len);
```

Same as `trahrhe_get_ehrhart_polynomials()`, for the ranking polynomials.
Entry 0 gives the rank of a point of the domain. Entry `L` gives the rank of
a point within a level `L` slice.

#### `trahrhe_get_inverted_polynomials_expr`

```c
trahrhe_expr_list_t *trahrhe_get_inverted_polynomials_expr(trahrhe_context_t *context);
```

Computes the trahrhe expressions: the closed forms of the inverses of the
ranking polynomials. The list has one entry per dimension of the domain:

- without tiling, entry `i` inverts dimension `i`;
- with tiling, entry `L < T` inverts level `L`, and the other entries are
  `NULL`.

With dichotomy, nothing is solved and every entry is `NULL`. The list is still
needed to generate the header.

Returns `NULL` on error, including when the exact closed forms cannot be
computed. The caller frees the list with `trahrhe_expr_list_free()` before
freeing the context.

### Trahrhe expressions

An expression is a list of pieces. Its generated code reads:

```c
for each piece:
    if (rank_min <= pc && pc <= rank_max && domain) {
        x = value;
        if (check) return x;
    }
```

| Function | Returns |
|----------|---------|
| `size_t trahrhe_expr_list_size(const trahrhe_expr_list_t *list)` | number of entries (= dimensions); 0 if `list` is `NULL` |
| `const trahrhe_expr_t *trahrhe_expr_list_get(const trahrhe_expr_list_t *list, size_t i)` | entry `i`, owned by the list; `NULL` if it has no closed form or `i` is out of range |
| `size_t trahrhe_expr_n_piece(const trahrhe_expr_t *expr)` | number of pieces; 0 if `expr` is `NULL` |
| `const trahrhe_expr_piece_t *trahrhe_expr_get_piece(const trahrhe_expr_t *expr, size_t i)` | piece `i`, owned by the expression; `NULL` if out of range |
| `__isl_give isl_pw_qpolynomial *trahrhe_expr_piece_get_rank_min(const trahrhe_expr_piece_t *piece)` | lowest rank of the piece: the ranking polynomial at its lexmin (a copy) |
| `__isl_give isl_pw_qpolynomial *trahrhe_expr_piece_get_rank_max(const trahrhe_expr_piece_t *piece)` | highest rank of the piece: the ranking polynomial at its lexmax (a copy) |
| `__isl_give isl_set *trahrhe_expr_piece_get_domain(const trahrhe_expr_piece_t *piece)` | constraints on the parameters and outer dimensions under which the piece applies (a copy) |
| `__isl_give isl_set *trahrhe_expr_piece_get_check(const trahrhe_expr_piece_t *piece)` | constraints the computed value must satisfy: the domain constraints, including the inverted dimension (a copy) |
| `const char *trahrhe_expr_piece_get_value(const trahrhe_expr_piece_t *piece)` | value of the inverted dimension when it is constant on the piece, as a C expression owned by the piece; `NULL` for a polynomial piece |
| `int trahrhe_expr_piece_get_degree(const trahrhe_expr_piece_t *piece)` | degree `d >= 1` of the polynomial whose real roots `x` give the inverted dimension (`floor(x)`, for `sum(coeff_k * x^k) = pc`); 0 for a piece of constant value; -1 if `piece` is `NULL` |
| `const char *trahrhe_expr_piece_get_coeff(const trahrhe_expr_piece_t *piece, int k)` | coefficient of `x^k`, `0 <= k <= degree`, as a C expression of type `long double` over the parameters and outer dimensions, owned by the piece; `NULL` otherwise |

The piece getters return `NULL` when `piece` is `NULL`.

#### `trahrhe_expr_list_free`

```c
void trahrhe_expr_list_free(trahrhe_expr_list_t *list);
```

Frees a list and its expressions. Call it before freeing the context that
computed the list. `NULL` is accepted.

### Code generation

#### `trahrhe_generate_header`

```c
int trahrhe_generate_header(trahrhe_context_t *context, FILE *const fp,
                            const trahrhe_expr_list_t *trahrhe_expressions);
```

Writes a C header to the stream `fp`, see
[The generated header](#the-generated-header). `trahrhe_expressions` is the
list returned by `trahrhe_get_inverted_polynomials_expr()` for the current
settings of the context. It is not modified, so several headers can be
generated from it.

Returns 0, or -1 on error: missing argument, a context that is not ready (see
`trahrhe_get_ehrhart_polynomials()`), a list whose size differs from the
number of dimensions, an invalid header level, or a write error on the
stream. The stream is neither flushed nor closed: check the result of
`fclose()` too.

#### `trahrhe_generate_maxcut_header`

```c
int trahrhe_generate_maxcut_header(trahrhe_context_t *context, FILE *const fp,
                                   const char *name);
```

Writes a C header with the largest cross-section of the slices of the input
domain. Dim 0 (`x1`) is cut into slices of width `t` aligned on `min(x1)`:
slice `b` holds `min(x1) + b*t <= x1 < min(x1) + (b+1)*t`. The header defines:

- `long int <name>(params..., long int b, long int t)`: the largest number of
  points of slice `b` with `c <= x2 < c + t`, over every `c` (`x2` is dim 1);
- `long int <name>_count(params..., long int s, long int t, long int c)`: the
  number of points with `s <= x1 < s + t` and `c <= x2 < c + t`, the Ehrhart
  quasi-polynomial of that window.

`t` is an argument, so one header serves every slice width. The maximum is
exact: `<name>()` loops over the window positions `c` in `[min(x2), max(x2)]`
(a bound computed by barvinok can be below the maximum). The names of the
arguments and locals never collide with those of the domain: a `_` is
appended when needed. The header does not depend on the tile level nor on the
trahrhe expressions, and can be included next to the one of
`trahrhe_generate_header()`.

Returns 0, or -1 on error: missing argument, a context without an input
domain, a domain with fewer than 2 dimensions or whose dims 0 and 1 are not
bounded, or a `name` that is not a C identifier. The stream is neither flushed
nor closed.

### Printing

These functions print in the human-readable format of the CLI's `-p` option.
The format may change between versions: do not parse it.

#### `trahrhe_print_polynomial`

```c
typedef enum {
    TRAHRHE_POLYNOMIAL_EHRHART = 0,
    TRAHRHE_POLYNOMIAL_RANKING = 1
} trahrhe_polynomial_type_t;

int trahrhe_print_polynomial(FILE *fp, __isl_keep isl_pw_qpolynomial *pwqp,
                             trahrhe_polynomial_type_t type);
```

Prints each piece of `pwqp` (validity domain and expression). `type` selects
the titles. `pwqp` is not freed.

Returns 0, or -1 if `fp` or `pwqp` is `NULL`, `type` is not one of the
constants, or the stream has an error.

#### `trahrhe_print_expr_list`

```c
int trahrhe_print_expr_list(trahrhe_context_t *context, FILE *fp,
                            const trahrhe_expr_list_t *list);
```

Prints the trahrhe expressions of `list`, one section per dimension of the
input domain of `context` (empty for the entries without a closed form).

Returns 0, or -1 if an argument is `NULL`, `context` has no input domain,
the size of `list` differs from its number of dimensions, or the stream has
an error.

### Version

`<trahrhe/version.h>`, included by `<trahrhe/trahrhe.h>`, defines the version
of the library the program is compiled against:

| Macro | Example |
|-------|---------|
| `TRAHRHE_VERSION_MAJOR`, `TRAHRHE_VERSION_MINOR`, `TRAHRHE_VERSION_PATCH` | `7`, `0`, `0` |
| `TRAHRHE_VERSION_STR` | `"7.0.0"`, or `"7.0.0-dev"` between releases |

## The generated header

The header contains only `static inline` functions taking and returning
`long int`. It includes `<math.h>` and `<complex.h>` (the closed forms of
exact mode need `-lm`), and
defines `ceild`, `floord`, `min` and `max` unless they are already defined.
It has no include guard: include it once per translation unit.

Arguments follow this order: rank (`pc`) or point coordinates first, then the
outer indices, then the parameters in the order of the domain, then the
slice bounds `lb<d>`, `ub<d>` of the enclosing dimensions.

### Without tiling

For a domain `[N] -> { [i, j, k] : ... }`:

| Function | Returns |
|----------|---------|
| `Ehrhart(N)` | number of points |
| `Ranking(i, j, k, N)` | rank of `(i, j, k)` (from 1) |
| `trahrhe_i(pc, N)` | `i` of the point of rank `pc` |
| `trahrhe_j(pc, i, N)` | `j` of the point of rank `pc`, given its `i` |
| `trahrhe_k(pc, i, j, N)` | `k` of the point of rank `pc`, given its `i` and `j` |

### With tiling

Every function is prefixed with the name of the dimension of its level. With
`T = 3` on the same domain:

| Level | Functions |
|-------|-----------|
| 0 (`i`) | `i_Ehrhart(N)`, `i_Ranking(i, j, k, N)`, `i_trahrhe_i(pc, N)` |
| 1 (`j`) | `j_Ehrhart(N, lbi, ubi)`, `j_Ehrhart_max(N)`, `j_Ranking(j, i, k, N, lbi, ubi)`, `j_trahrhe_j(pc, N, lbi, ubi)` |
| 2 (`k`) | `k_Ehrhart(N, lbi, ubi, lbj, ubj)`, `k_Ehrhart_max(N)`, `k_Ranking(k, i, j, N, lbi, ubi, lbj, ubj)`, `k_trahrhe_k(pc, N, lbi, ubi, lbj, ubj)` |

At level `L >= 1`, `pc` is a rank within the slice. `<d>_Ehrhart_max(N)` is
the largest `<d>_Ehrhart` over the slices of width 1 (`lb == ub` at every
enclosing level).

### Exact mode

With dichotomy disabled, each `trahrhe_<x>` is split into
`trahrhe_<x>_closed_form` (the closed form, using the `trahrhe_real_roots`
helper emitted once at the top of the header),
`trahrhe_<x>_dichotomy` (the binary search) and `trahrhe_<x>`, which
returns the closed form when it is checked to be correct and the binary
search otherwise. Two macros can be defined before including the header:

| Macro | Default | Purpose |
|-------|---------|---------|
| `TRAHRHE_NO_SOLUTION` | `LONG_MIN` | value returned by `trahrhe_<x>_closed_form` when no piece applies |
| `TRAHRHE_FALLBACK(function_name)` | `((void)0)` | called each time `trahrhe_<x>` falls back to the binary search, for example to count fallbacks |

### Out of the domain

Called with parameters or a point outside the domain, `Ehrhart`, `Ranking`,
`Ehrhart_max` and the binary searches print `no corresponding domain` on
`stderr` and call `exit(1)`.
