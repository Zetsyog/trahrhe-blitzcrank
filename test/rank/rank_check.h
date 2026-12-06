/**
 * @file
 * Rank checker for trahrhe-generated headers.
 *
 * A domain test file (test/rank/<domain>.c) contains the *real* loop nest
 * scanning the domain. It looks like:
 *
 *     #define NDIM 3            // number of loop dimensions
 *     #define NPARAM 1          // number of program parameters
 *     #define D0 i              // name of each dimension, outermost first
 *     #define D1 j
 *     #define D2 k
 *     #include "rank_check.h"
 *
 *     static const long PARAM_SETS[][RC_NPARAM_ALLOC] = {{1}, {5}, {9}};
 *
 *     static void enumerate(const long *p, rc_points *out) {
 *         const long N = p[0];
 *         for (long i = 0; i < N; i++)
 *             for (long j = 0; j <= i; j++)
 *                 for (long k = 0; k <= j; k++)
 *                     VISIT(out, i, j, k);
 *     }
 *
 *     RC_MAIN()
 *
 * The test driver generates `trahrhe_generated.h` with the CLI, compiles the
 * domain file with -DTRAHRHE_TILE=<tile level> and runs it.
 *
 * What is checked, for every parameter set:
 *
 *  - every iteration of the loop nest increments a counter (the real rank,
 *    starting at 1) and Ranking(point, params) must equal it;
 *  - trahrhe_<d>(counter, outer indices, params) must give back the index of
 *    dimension d of the current iteration (inversion of the ranking);
 *  - Ehrhart(params) must equal the total number of iterations.
 *
 * With tiling (TRAHRHE_TILE = T >= 1) the level 0 functions are prefixed
 * by the outermost dimension name (i_Ranking, i_trahrhe_i, ...). For each
 * deeper level L in [1, T-1] (dimension D_L), the generated functions work on
 * a slice of the domain where every enclosing dimension d < L is bounded by
 * [lb_d, ub_d], and points of the slice are ranked with D_L outermost
 * followed by the other dimensions in their original order. For many slices
 * we check D_L_Ranking, D_L_trahrhe_D_L and D_L_Ehrhart in the same way as
 * above, and D_L_Ehrhart_max(params) against the largest width-1 slice
 * (lb_d == ub_d for every enclosing level).
 *
 * Other checks, selected at compile time (one test kind each, see
 * test/CMakeLists.txt):
 *
 *  - RC_TILED_EXECUTION (T >= 1): instead of the checks above, the domain
 *    is tiled with the generated functions as a user program does, for
 *    several tile volumes (see rc_check_tiled): every point must be visited
 *    exactly once, the tiles of a level must be contiguous and their sizes
 *    within one index width of the volume.
 *  - RC_ROUNDTRIP (T == 0): no enumeration. The domain file also defines
 *    LARGE_PARAM_SETS and `static int in_domain(const long *x, const long *p)`
 *    (its constraints). For ranks pc in [1, Ehrhart], the point given by
 *    trahrhe_<d> must be in the domain and its Ranking must be pc.
 *  - RC_BENCH (with RC_ROUNDTRIP): also times the inversion. With
 *    TRAHRHE_TILE >= 1 (without RC_ROUNDTRIP): times the level functions on
 *    random tile paths. Used by bench/solver/, not by the test suite.
 */
#ifndef TRAHRHE_RANK_CHECK_H
#define TRAHRHE_RANK_CHECK_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/**
 * @brief Count the calls where an exact closed form (-n) was wrong or missing
 * and the generated code fell back to the dichotomic search
 */
static long rc_fallbacks = 0;
#define TRAHRHE_FALLBACK(function_name) ((void)(function_name), rc_fallbacks++)

#include "trahrhe_generated.h"

#ifndef TRAHRHE_TILE
#error "TRAHRHE_TILE must be defined (0 = no tiling)"
#endif
#ifndef NDIM
#error "NDIM must be defined before including rank_check.h"
#endif
#ifndef NPARAM
#error "NPARAM must be defined before including rank_check.h"
#endif
#if NDIM > 6
#error "rank_check.h supports at most 6 dimensions"
#endif
#if TRAHRHE_TILE > NDIM
#error "TRAHRHE_TILE cannot be greater than NDIM"
#endif

/* Maximum number of distinct bound values tried per enclosing dimension when
 * enumerating slices. Keeps the number of slices tractable. */
#ifndef RC_MAX_BOUND_VALUES
#define RC_MAX_BOUND_VALUES 7
#endif

#define RC_NPARAM_ALLOC (NPARAM > 0 ? NPARAM : 1)
#define RC_MAX_ARGS 24

#define RC_CAT_(a, b) a##b
#define RC_CAT(a, b) RC_CAT_(a, b)
#define RC_STR_(a) #a
#define RC_STR(a) RC_STR_(a)

/* -------------------------------------------------------------------------
 * Points collected from the loop nest
 * ---------------------------------------------------------------------- */
typedef struct {
	long *data; /**< n * NDIM longs */
	size_t n;
	size_t cap;
} rc_points;

static void rc_push(rc_points *ps, const long *x) {
	if (ps->n == ps->cap) {
		ps->cap = ps->cap ? 2 * ps->cap : 1024;
		ps->data = realloc(ps->data, ps->cap * NDIM * sizeof(long));
		if (ps->data == NULL) {
			fprintf(stderr, "rank-check: out of memory\n");
			exit(2);
		}
	}
	memcpy(ps->data + ps->n * NDIM, x, NDIM * sizeof(long));
	ps->n++;
}

#define RC_PT(ps, idx) ((ps)->data + (size_t)(idx) * NDIM)

/** @brief Called from the innermost loop body of the domain file */
#define VISIT(out, ...)                                                        \
	do {                                                                       \
		const long rc_pt_[NDIM] = {__VA_ARGS__};                               \
		rc_push((out), rc_pt_);                                                \
	} while (0)

/* -------------------------------------------------------------------------
 * Calling generated functions with a runtime number of arguments.
 * All generated functions take and return `long int`, so calling through a
 * pointer of the exact arity is well defined.
 * ---------------------------------------------------------------------- */
typedef long (*rc_fn)(void);
#define RC_FN(f) ((rc_fn)(f))

static long rc_call(rc_fn f, int n, const long *a) {
	typedef long L;
	switch (n) {
	case 0: return ((L(*)(void))f)();
	case 1: return ((L(*)(L))f)(a[0]);
	case 2: return ((L(*)(L, L))f)(a[0], a[1]);
	case 3: return ((L(*)(L, L, L))f)(a[0], a[1], a[2]);
	case 4: return ((L(*)(L, L, L, L))f)(a[0], a[1], a[2], a[3]);
	case 5: return ((L(*)(L, L, L, L, L))f)(a[0], a[1], a[2], a[3], a[4]);
	case 6:
		return ((L(*)(L, L, L, L, L, L))f)(a[0], a[1], a[2], a[3], a[4], a[5]);
	case 7:
		return ((L(*)(L, L, L, L, L, L, L))f)(a[0], a[1], a[2], a[3], a[4],
											   a[5], a[6]);
	case 8:
		return ((L(*)(L, L, L, L, L, L, L, L))f)(a[0], a[1], a[2], a[3], a[4],
												  a[5], a[6], a[7]);
	case 9:
		return ((L(*)(L, L, L, L, L, L, L, L, L))f)(
			a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8]);
	case 10:
		return ((L(*)(L, L, L, L, L, L, L, L, L, L))f)(
			a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8], a[9]);
	case 11:
		return ((L(*)(L, L, L, L, L, L, L, L, L, L, L))f)(
			a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8], a[9], a[10]);
	case 12:
		return ((L(*)(L, L, L, L, L, L, L, L, L, L, L, L))f)(
			a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8], a[9], a[10],
			a[11]);
	case 13:
		return ((L(*)(L, L, L, L, L, L, L, L, L, L, L, L, L))f)(
			a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8], a[9], a[10],
			a[11], a[12]);
	case 14:
		return ((L(*)(L, L, L, L, L, L, L, L, L, L, L, L, L, L))f)(
			a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8], a[9], a[10],
			a[11], a[12], a[13]);
	case 15:
		return ((L(*)(L, L, L, L, L, L, L, L, L, L, L, L, L, L, L))f)(
			a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8], a[9], a[10],
			a[11], a[12], a[13], a[14]);
	case 16:
		return ((L(*)(L, L, L, L, L, L, L, L, L, L, L, L, L, L, L, L))f)(
			a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8], a[9], a[10],
			a[11], a[12], a[13], a[14], a[15]);
	default:
		fprintf(stderr, "rank-check: arity %d not supported\n", n);
		exit(2);
	}
}

/* -------------------------------------------------------------------------
 * Context printed when a generated function aborts the program
 * (generated code calls exit(1) on "no corresponding domain").
 * ---------------------------------------------------------------------- */
static char rc_context[1024];
static int rc_in_call = 0;

static void rc_atexit(void) {
	if (rc_in_call) {
		fprintf(stderr, "rank-check: generated function aborted while: %s\n",
				rc_context);
	}
}

static void rc_fmt_args(char *buf, size_t size, int n, const long *a) {
	size_t off = 0;
	for (int i = 0; i < n && off < size; i++) {
		off += snprintf(buf + off, size - off, "%s%ld", i ? ", " : "", a[i]);
	}
}

static long rc_eval(const char *name, rc_fn f, int n, const long *a) {
	char args[512] = {0};
	rc_fmt_args(args, sizeof(args), n, a);
	snprintf(rc_context, sizeof(rc_context), "%s(%s)", name, args);
	rc_in_call = 1;
	long r = rc_call(f, n, a);
	rc_in_call = 0;
	return r;
}

static long rc_failures = 0;
static long rc_checks = 0;
#define RC_MAX_REPORTED_FAILURES 20

/**
 * @brief a check that is not a comparison of values: rc_context describes it
 * @param ok Whether the check passed.
 * @param what Description of the check, printed on failure.
 */
static void rc_assert(int ok, const char *what) {
	rc_checks++;
	if (ok) {
		return;
	}
	rc_failures++;
	if (rc_failures <= RC_MAX_REPORTED_FAILURES) {
		fprintf(stderr, "FAIL: %s  [%s]\n", rc_context, what);
	} else if (rc_failures == RC_MAX_REPORTED_FAILURES + 1) {
		fprintf(stderr, "(further failures not reported)\n");
	}
}

static void rc_expect(long got, long expected, const char *what) {
	rc_checks++;
	if (got == expected) {
		return;
	}
	rc_failures++;
	if (rc_failures <= RC_MAX_REPORTED_FAILURES) {
		fprintf(stderr, "FAIL: %s -> got %ld, expected %ld  [%s]\n",
				rc_context, got, expected, what);
	} else if (rc_failures == RC_MAX_REPORTED_FAILURES + 1) {
		fprintf(stderr, "(further failures not reported)\n");
	}
}

/* -------------------------------------------------------------------------
 * Generated functions used for the requested mode
 * ---------------------------------------------------------------------- */
#if TRAHRHE_TILE == 0
static const rc_fn RC_EHRHART = RC_FN(Ehrhart);
static const rc_fn RC_RANKING = RC_FN(Ranking);
static const rc_fn RC_TRAHRHE[NDIM] = {
	RC_FN(RC_CAT(trahrhe_, D0)),
#if NDIM >= 2
	RC_FN(RC_CAT(trahrhe_, D1)),
#endif
#if NDIM >= 3
	RC_FN(RC_CAT(trahrhe_, D2)),
#endif
#if NDIM >= 4
	RC_FN(RC_CAT(trahrhe_, D3)),
#endif
#if NDIM >= 5
	RC_FN(RC_CAT(trahrhe_, D4)),
#endif
#if NDIM >= 6
	RC_FN(RC_CAT(trahrhe_, D5)),
#endif
};
static const char *const RC_TRAHRHE_NAMES[NDIM] = {
	"trahrhe_" RC_STR(D0),
#if NDIM >= 2
	"trahrhe_" RC_STR(D1),
#endif
#if NDIM >= 3
	"trahrhe_" RC_STR(D2),
#endif
#if NDIM >= 4
	"trahrhe_" RC_STR(D3),
#endif
#if NDIM >= 5
	"trahrhe_" RC_STR(D4),
#endif
#if NDIM >= 6
	"trahrhe_" RC_STR(D5),
#endif
};
#else
typedef struct {
	const char *dim;
	rc_fn ehrhart, ehrhart_max, ranking, trahrhe;
} rc_level;

#define RC_LEVEL(D, MAX)                                                       \
	{RC_STR(D), RC_FN(RC_CAT(D, _Ehrhart)), MAX, RC_FN(RC_CAT(D, _Ranking)),   \
	 RC_FN(RC_CAT(RC_CAT(D, _trahrhe_), D))}
#define RC_LEVEL_N(D) RC_LEVEL(D, RC_FN(RC_CAT(D, _Ehrhart_max)))

static const rc_level RC_LEVELS[TRAHRHE_TILE] = {
	RC_LEVEL(D0, NULL),
#if TRAHRHE_TILE >= 2
	RC_LEVEL_N(D1),
#endif
#if TRAHRHE_TILE >= 3
	RC_LEVEL_N(D2),
#endif
#if TRAHRHE_TILE >= 4
	RC_LEVEL_N(D3),
#endif
#if TRAHRHE_TILE >= 5
	RC_LEVEL_N(D4),
#endif
#if TRAHRHE_TILE >= 6
	RC_LEVEL_N(D5),
#endif
};
#endif

/* -------------------------------------------------------------------------
 * Checks
 * ---------------------------------------------------------------------- */
static int rc_lex_cmp(const long *a, const long *b) {
	for (int d = 0; d < NDIM; d++) {
		if (a[d] != b[d]) {
			return a[d] < b[d] ? -1 : 1;
		}
	}
	return 0;
}

static int rc_cmp_qsort(const void *a, const void *b) {
	return rc_lex_cmp((const long *)a, (const long *)b);
}

static void rc_check_loop_order(const rc_points *pts) {
	for (size_t i = 1; i < pts->n; i++) {
		if (rc_lex_cmp(RC_PT(pts, i - 1), RC_PT(pts, i)) >= 0) {
			fprintf(stderr,
					"rank-check: test bug: the loop nest of this test does not "
					"scan the domain in strictly increasing lexicographic "
					"order (point #%zu)\n",
					i);
			exit(2);
		}
	}
}

/**
 * @brief Build `prefix..., params..., bounds...` into args
 * @param args Filled with the arguments.
 * @param prefix Arguments before the parameters.
 * @param nprefix Number of prefix arguments.
 * @param params The NPARAM parameters.
 * @param bounds Arguments after the parameters (tile bounds).
 * @param nbounds Number of bounds.
 * @return The number of arguments.
 */
static int rc_args(long *args, const long *prefix, int nprefix,
				   const long *params, const long *bounds, int nbounds) {
	int n = 0;
	for (int i = 0; i < nprefix; i++) {
		args[n++] = prefix[i];
	}
	for (int i = 0; i < NPARAM; i++) {
		args[n++] = params[i];
	}
	for (int i = 0; i < nbounds; i++) {
		args[n++] = bounds[i];
	}
	return n;
}

/**
 * @brief Full-domain check: level 0 (or the whole thing when there is no
 * tiling)
 * @param params The parameters.
 * @param pts The points of the domain at these parameters.
 */
static void rc_check_full_domain(const long *params, const rc_points *pts) {
	long args[RC_MAX_ARGS];
	int n;
#if TRAHRHE_TILE == 0
	const char *ehr_name = "Ehrhart";
	const char *rank_name = "Ranking";
	rc_fn ehrhart = RC_EHRHART, ranking = RC_RANKING;
#else
	char ehr_name[64], rank_name[64], tra_name[96];
	snprintf(ehr_name, sizeof ehr_name, "%s_Ehrhart", RC_LEVELS[0].dim);
	snprintf(rank_name, sizeof rank_name, "%s_Ranking", RC_LEVELS[0].dim);
	snprintf(tra_name, sizeof tra_name, "%s_trahrhe_%s", RC_LEVELS[0].dim,
			 RC_LEVELS[0].dim);
	rc_fn ehrhart = RC_LEVELS[0].ehrhart, ranking = RC_LEVELS[0].ranking;
#endif

	/* Walk the loop nest in order: the counter is the real rank */
	long counter = 0;
	for (size_t idx = 0; idx < pts->n; idx++) {
		const long *x = RC_PT(pts, idx);
		counter++;

		n = rc_args(args, x, NDIM, params, NULL, 0);
		rc_expect(rc_eval(rank_name, ranking, n, args), counter,
				  "ranking == loop counter");

#if TRAHRHE_TILE == 0
		/* trahrhe_d(pc, x_0 .. x_{d-1}, params) == x_d */
		for (int d = 0; d < NDIM; d++) {
			long prefix[NDIM + 1];
			prefix[0] = counter;
			memcpy(prefix + 1, x, d * sizeof(long));
			n = rc_args(args, prefix, d + 1, params, NULL, 0);
			rc_expect(rc_eval(RC_TRAHRHE_NAMES[d], RC_TRAHRHE[d], n, args),
					  x[d], "trahrhe(loop counter) == loop index");
		}
#else
		long prefix[1] = {counter};
		n = rc_args(args, prefix, 1, params, NULL, 0);
		rc_expect(rc_eval(tra_name, RC_LEVELS[0].trahrhe, n, args), x[0],
				  "trahrhe(loop counter) == loop index");
#endif
	}

	n = rc_args(args, NULL, 0, params, NULL, 0);
	rc_expect(rc_eval(ehr_name, ehrhart, n, args), counter,
			  "Ehrhart == number of iterations");
}

#if TRAHRHE_TILE >= 2
/**
 * @brief Distinct values taken by dimension d over all points, subsampled
 * @param pts The points.
 * @param d The dimension.
 * @param out Filled with the values, sorted (at most RC_MAX_BOUND_VALUES).
 * @return The number of values.
 */
static size_t rc_bound_values(const rc_points *pts, int d, long *out) {
	long *all = malloc(pts->n * sizeof(long));
	size_t nall = 0;
	for (size_t i = 0; i < pts->n; i++) {
		long v = RC_PT(pts, i)[d];
		size_t j = 0;
		while (j < nall && all[j] != v) {
			j++;
		}
		if (j == nall) {
			all[nall++] = v;
		}
	}
	/* sort */
	for (size_t i = 1; i < nall; i++) {
		long v = all[i];
		size_t j = i;
		while (j > 0 && all[j - 1] > v) {
			all[j] = all[j - 1];
			j--;
		}
		all[j] = v;
	}
	size_t nout = 0;
	if (nall <= RC_MAX_BOUND_VALUES) {
		for (size_t i = 0; i < nall; i++) {
			out[nout++] = all[i];
		}
	} else {
		/* evenly spaced, always keeping the first and last values */
		for (size_t i = 0; i < RC_MAX_BOUND_VALUES; i++) {
			size_t pos = i * (nall - 1) / (RC_MAX_BOUND_VALUES - 1);
			out[nout++] = all[pos];
		}
	}
	free(all);
	return nout;
}

/**
 * @brief Reorder point x for level L: x_L first, then the other dims in order
 * @param x The point.
 * @param L The level.
 * @param y Filled with the reordered point.
 */
static void rc_reorder(const long *x, int L, long *y) {
	int n = 0;
	y[n++] = x[L];
	for (int d = 0; d < NDIM; d++) {
		if (d != L) {
			y[n++] = x[d];
		}
	}
}

static long rc_slices_checked = 0;

static void rc_check_slice(int L, const long *params, const rc_points *pts,
						   const long *bounds) {
	/* collect the points of the slice, reordered for this level */
	rc_points slice = {0};
	for (size_t i = 0; i < pts->n; i++) {
		const long *x = RC_PT(pts, i);
		int inside = 1;
		for (int d = 0; d < L && inside; d++) {
			inside = bounds[2 * d] <= x[d] && x[d] <= bounds[2 * d + 1];
		}
		if (inside) {
			long y[NDIM];
			rc_reorder(x, L, y);
			rc_push(&slice, y);
		}
	}
	if (slice.n == 0) {
		free(slice.data);
		return;
	}
	qsort(slice.data, slice.n, NDIM * sizeof(long), rc_cmp_qsort);
	rc_slices_checked++;

	const rc_level *lvl = &RC_LEVELS[L];
	char ehr_name[64], rank_name[64], tra_name[96];
	snprintf(ehr_name, sizeof ehr_name, "%s_Ehrhart", lvl->dim);
	snprintf(rank_name, sizeof rank_name, "%s_Ranking", lvl->dim);
	snprintf(tra_name, sizeof tra_name, "%s_trahrhe_%s", lvl->dim, lvl->dim);

	long args[RC_MAX_ARGS];
	int n;
	long counter = 0;
	for (size_t i = 0; i < slice.n; i++) {
		const long *y = RC_PT(&slice, i);
		counter++;
		n = rc_args(args, y, NDIM, params, bounds, 2 * L);
		rc_expect(rc_eval(rank_name, lvl->ranking, n, args), counter,
				  "slice ranking == counter");

		long prefix[1] = {counter};
		n = rc_args(args, prefix, 1, params, bounds, 2 * L);
		rc_expect(rc_eval(tra_name, lvl->trahrhe, n, args), y[0],
				  "slice trahrhe(counter) == index");
	}
	n = rc_args(args, NULL, 0, params, bounds, 2 * L);
	rc_expect(rc_eval(ehr_name, lvl->ehrhart, n, args), counter,
			  "slice Ehrhart == slice size");
	free(slice.data);
}

static void rc_check_level(int L, const long *params, const rc_points *pts) {
	/* candidate bound values for every enclosing dimension */
	long values[NDIM][RC_MAX_BOUND_VALUES];
	size_t nvalues[NDIM];
	for (int d = 0; d < L; d++) {
		nvalues[d] = rc_bound_values(pts, d, values[d]);
	}

	/* odometer over (lb_d, ub_d) index pairs with lb <= ub, for d < L */
	size_t lo[NDIM] = {0}, hi[NDIM] = {0};
	for (;;) {
		long bounds[2 * NDIM];
		for (int d = 0; d < L; d++) {
			bounds[2 * d] = values[d][lo[d]];
			bounds[2 * d + 1] = values[d][hi[d]];
		}
		rc_check_slice(L, params, pts, bounds);

		int d = L - 1;
		for (; d >= 0; d--) {
			if (hi[d] + 1 < nvalues[d]) {
				hi[d]++;
				break;
			}
			if (lo[d] + 1 < nvalues[d]) {
				lo[d]++;
				hi[d] = lo[d];
				break;
			}
			lo[d] = hi[d] = 0;
		}
		if (d < 0) {
			break;
		}
	}

	/* Ehrhart_max == size of the largest width-1 slice, i.e. the largest
	 * group of points sharing the same values for dims 0..L-1. Points are in
	 * lexicographic order so such groups are contiguous. */
	long best = 0, run = 0;
	for (size_t i = 0; i < pts->n; i++) {
		const long *x = RC_PT(pts, i);
		int same = i > 0 && memcmp(RC_PT(pts, i - 1), x, L * sizeof(long)) == 0;
		run = same ? run + 1 : 1;
		if (run > best) {
			best = run;
		}
	}
	char max_name[64];
	snprintf(max_name, sizeof max_name, "%s_Ehrhart_max", RC_LEVELS[L].dim);
	long args[RC_MAX_ARGS];
	int n = rc_args(args, NULL, 0, params, NULL, 0);
	rc_expect(rc_eval(max_name, RC_LEVELS[L].ehrhart_max, n, args), best,
			  "Ehrhart_max == largest width-1 slice");
}
#endif /* TRAHRHE_TILE >= 2 */

#ifdef RC_TILED_EXECUTION
#if TRAHRHE_TILE < 1
#error "RC_TILED_EXECUTION needs TRAHRHE_TILE >= 1"
#endif
/* -------------------------------------------------------------------------
 * Tiled execution: tile the domain with the generated functions as a user
 * program does, and check that every point is visited exactly once.
 *
 * At level L, inside the box set by the enclosing tiles (dims d < L bounded
 * by [lb_d, ub_d]), with total = <D_L>_Ehrhart(box) and a tile volume vol:
 *
 *     for t in 0 .. ceil(total / vol) - 1:
 *         lb = <D_L>_trahrhe_<D_L>(t * vol + 1, box)
 *         ub = (t + 1) * vol >= total ? <D_L>_trahrhe_<D_L>(total, box)
 *                                     : <D_L>_trahrhe_<D_L>((t + 1) * vol + 1, box) - 1
 *         (lb > ub: empty tile)
 *
 * and the tile [lb, ub] is the box of level L + 1 (or a leaf at the last
 * level, whose points are visited).
 * ---------------------------------------------------------------------- */
static const rc_points *rc_tl_pts;
static int rc_tl_dim;
static long rc_tiles = 0, rc_empty_tiles = 0;

/**
 * @brief order point indices by dimension rc_tl_dim, then by index
 * @param a Pointer to the first index (into rc_tl_pts).
 * @param b Pointer to the second index.
 * @return < 0, 0 or > 0, as for qsort().
 */
static int rc_tl_cmp(const void *a, const void *b) {
	size_t ia = *(const size_t *)a, ib = *(const size_t *)b;
	long va = RC_PT(rc_tl_pts, ia)[rc_tl_dim];
	long vb = RC_PT(rc_tl_pts, ib)[rc_tl_dim];
	if (va != vb) {
		return va < vb ? -1 : 1;
	}
	return ia < ib ? -1 : ia > ib;
}

/**
 * @brief first position in sorted[0 .. n) whose dimension L is >= v
 * @param pts The points.
 * @param sorted Indices of points, sorted by dimension L.
 * @param n Number of indices.
 * @param L The dimension.
 * @param v The searched value.
 * @return The position, n if there is none.
 */
static size_t rc_tl_lower(const rc_points *pts, const size_t *sorted, size_t n,
						  int L, long v) {
	size_t lo = 0, hi = n;
	while (lo < hi) {
		size_t mid = lo + (hi - lo) / 2;
		if (RC_PT(pts, sorted[mid])[L] < v) {
			lo = mid + 1;
		} else {
			hi = mid;
		}
	}
	return lo;
}

/** @brief tile volume rules, see rc_tl_volume */
#define RC_TL_NRULES 7

static long rc_tl_volume(int rule, long total) {
	switch (rule) {
	case 0: return 1;
	case 1: return 2;
	case 2: return 3;
	case 3: return total / 2 > 0 ? total / 2 : 1;
	case 4: return total / 5 > 0 ? total / 5 : 1;
	case 5: return total;
	default: return total + 3;
	}
}

static void rc_tl_describe(int L, long t, long vol, long lb, long ub,
						   const long *bounds) {
	int off = snprintf(rc_context, sizeof rc_context,
					   "level %d (%s), tile %ld, vol %ld: [%ld, %ld]", L,
					   RC_LEVELS[L].dim, t, vol, lb, ub);
	for (int d = 0; d < L && off < (int)sizeof rc_context; d++) {
		off += snprintf(rc_context + off, sizeof rc_context - off,
						"%s%s in [%ld, %ld]", d ? ", " : " in box ",
						RC_LEVELS[d].dim, bounds[2 * d], bounds[2 * d + 1]);
	}
}

static void rc_tile_level(int L, const int *rules, const long *params,
						  long *bounds, const size_t *box, size_t nbox,
						  int *visited) {
	const rc_points *pts = rc_tl_pts;
	const rc_level *lvl = &RC_LEVELS[L];
	char ehr_name[64], tra_name[96];
	snprintf(ehr_name, sizeof ehr_name, "%s_Ehrhart", lvl->dim);
	snprintf(tra_name, sizeof tra_name, "%s_trahrhe_%s", lvl->dim, lvl->dim);

	long args[RC_MAX_ARGS];
	int n = rc_args(args, NULL, 0, params, bounds, 2 * L);
	long total = rc_eval(ehr_name, lvl->ehrhart, n, args);
	rc_expect(total, (long)nbox, "tile box Ehrhart == points in the box");
	if (total != (long)nbox || nbox == 0) {
		return; /* the ranks cannot be trusted in this box */
	}

	/* points of the box ordered by dimension L */
	size_t *sorted = malloc(nbox * sizeof(size_t));
	memcpy(sorted, box, nbox * sizeof(size_t));
	rc_tl_dim = L;
	qsort(sorted, nbox, sizeof(size_t), rc_tl_cmp);
	long xmin = RC_PT(pts, sorted[0])[L];
	long xmax = RC_PT(pts, sorted[nbox - 1])[L];
	/* largest number of points of the box sharing one value of dim L */
	long wmax = 0, run = 0;
	for (size_t i = 0; i < nbox; i++) {
		int same = i > 0 && RC_PT(pts, sorted[i - 1])[L] ==
								RC_PT(pts, sorted[i])[L];
		run = same ? run + 1 : 1;
		if (run > wmax) {
			wmax = run;
		}
	}

	long vol = rc_tl_volume(rules[L], total);
	long ntiles = (total + vol - 1) / vol;
	long prev_ub = xmin - 1, sum = 0;
	for (long t = 0; t < ntiles; t++) {
		int last = (t + 1) * vol >= total;
		long prefix[1] = {t * vol + 1};
		n = rc_args(args, prefix, 1, params, bounds, 2 * L);
		long lb = rc_eval(tra_name, lvl->trahrhe, n, args);
		prefix[0] = last ? total : (t + 1) * vol + 1;
		n = rc_args(args, prefix, 1, params, bounds, 2 * L);
		long ub = rc_eval(tra_name, lvl->trahrhe, n, args) - (last ? 0 : 1);
		rc_tiles++;

		rc_tl_describe(L, t, vol, lb, ub, bounds);
		rc_assert(lb == prev_ub + 1,
				  t == 0 ? "first tile starts at the smallest index"
						 : "tile starts right after the previous tile");
		if (last) {
			rc_assert(ub == xmax, "last tile ends at the largest index");
		}
		prev_ub = ub;
		if (lb > ub) {
			rc_assert(lb == ub + 1, "empty tile has ub == lb - 1");
			rc_assert(!last, "last tile is not empty");
			rc_empty_tiles++;
			continue;
		}

		size_t lo = rc_tl_lower(pts, sorted, nbox, L, lb);
		size_t hi = rc_tl_lower(pts, sorted, nbox, L, ub + 1);
		long count = (long)(hi - lo);
		sum += count;
		rc_assert(count > 0, "tile that is not empty has points");
		/* trahrhe(pc) is the index whose ranks contain pc: each end of the
		 * tile is off by less than the width of one index */
		rc_assert(count < vol + wmax, "tile size < vol + largest index width");
		if (!last) {
			rc_assert(count > vol - wmax,
					  "tile size > vol - largest index width");
		}
		if (count == 0) {
			continue;
		}

		if (L + 1 < TRAHRHE_TILE) {
			bounds[2 * L] = lb;
			bounds[2 * L + 1] = ub;
			rc_tile_level(L + 1, rules, params, bounds, sorted + lo,
						  (size_t)count, visited);
		} else {
			for (size_t i = lo; i < hi; i++) {
				visited[sorted[i]]++;
			}
		}
	}
	rc_tl_describe(L, ntiles, vol, xmin, xmax, bounds);
	rc_assert(sum == total, "tile sizes add up to the box Ehrhart");
	free(sorted);
}

static void rc_check_tiled(const long *params, const rc_points *pts) {
	rc_tl_pts = pts;
	size_t *all = malloc(pts->n * sizeof(size_t));
	int *visited = malloc(pts->n * sizeof(int));
	for (size_t i = 0; i < pts->n; i++) {
		all[i] = i;
	}
	/* every level uses the same volume rule (shift 0), or rules shifted by
	 * the level (shift 1), so deep and shallow levels get different tile
	 * shapes */
	for (int shift = 0; shift < (TRAHRHE_TILE > 1 ? 2 : 1); shift++) {
		for (int r = 0; r < RC_TL_NRULES; r++) {
			int rules[TRAHRHE_TILE];
			for (int L = 0; L < TRAHRHE_TILE; L++) {
				rules[L] = (r + shift * L) % RC_TL_NRULES;
			}
			long bounds[2 * NDIM] = {0};
			memset(visited, 0, pts->n * sizeof(int));
			rc_tile_level(0, rules, params, bounds, all, pts->n, visited);

			for (size_t i = 0; i < pts->n; i++) {
				const long *x = RC_PT(pts, i);
				int off = snprintf(rc_context, sizeof rc_context,
								   "rules %d shift %d, point (", r, shift);
				for (int d = 0; d < NDIM && off < (int)sizeof rc_context; d++) {
					off += snprintf(rc_context + off, sizeof rc_context - off,
									"%s%ld", d ? ", " : "", x[d]);
				}
				if (off < (int)sizeof rc_context) {
					snprintf(rc_context + off, sizeof rc_context - off, ")");
				}
				rc_expect(visited[i], 1, "point visited exactly once");
			}
		}
	}
	free(visited);
	free(all);
}
#endif /* RC_TILED_EXECUTION */

#ifdef RC_ROUNDTRIP
#if TRAHRHE_TILE != 0
#error "RC_ROUNDTRIP needs TRAHRHE_TILE == 0"
#endif
#if defined(RC_TILED_EXECUTION)
#error "RC_ROUNDTRIP and RC_TILED_EXECUTION are exclusive"
#endif
/* -------------------------------------------------------------------------
 * Round trip with large parameters, without enumerating the domain: for
 * ranks pc in [1, Ehrhart], x = (trahrhe_D0(pc), trahrhe_D1(pc, x0), ...)
 * must lie in the domain (in_domain() of the domain file) and
 * Ranking(x) must give back pc.
 * ---------------------------------------------------------------------- */
#ifndef RC_ROUNDTRIP_RANDOM_RANKS
#define RC_ROUNDTRIP_RANDOM_RANKS 2000
#endif

static int in_domain(const long *x, const long *p);

static long rc_ranks_checked = 0;
static long rc_total_size = 0; /* sum of Ehrhart over the parameter sets */
static unsigned long long rc_lcg = 0x9E3779B97F4A7C15ULL;

/**
 * @brief deterministic rank in [1, E]
 * @param E Number of points (E >= 1).
 * @return The rank.
 */
static long rc_random_rank(long E) {
	rc_lcg = rc_lcg * 6364136223846793005ULL + 1442695040888963407ULL;
	return 1 + (long)((rc_lcg >> 1) % (unsigned long long)E);
}

static void rc_roundtrip_rank(const long *params, long pc) {
	long x[NDIM], args[RC_MAX_ARGS];
	rc_ranks_checked++;
	for (int d = 0; d < NDIM; d++) {
		long prefix[NDIM + 1];
		prefix[0] = pc;
		memcpy(prefix + 1, x, d * sizeof(long));
		int n = rc_args(args, prefix, d + 1, params, NULL, 0);
		x[d] = rc_eval(RC_TRAHRHE_NAMES[d], RC_TRAHRHE[d], n, args);
	}

	int off = snprintf(rc_context, sizeof rc_context, "pc %ld -> (", pc);
	for (int d = 0; d < NDIM && off < (int)sizeof rc_context; d++) {
		off += snprintf(rc_context + off, sizeof rc_context - off, "%s%ld",
						d ? ", " : "", x[d]);
	}
	if (off < (int)sizeof rc_context) {
		snprintf(rc_context + off, sizeof rc_context - off, ")");
	}
	int inside = in_domain(x, params);
	rc_assert(inside, "trahrhe(pc) is a point of the domain");
	if (!inside) {
		return; /* Ranking would exit(1) */
	}
	int n = rc_args(args, x, NDIM, params, NULL, 0);
	rc_expect(rc_eval("Ranking", RC_RANKING, n, args), pc,
			  "Ranking(trahrhe(pc)) == pc");
}

static void rc_check_roundtrip(const long *params) {
	long args[RC_MAX_ARGS];
	int n = rc_args(args, NULL, 0, params, NULL, 0);
	long E = rc_eval("Ehrhart", RC_EHRHART, n, args);
	rc_assert(E > 0, "Ehrhart > 0 (choose a non-empty parameter set)");
	if (E <= 0) {
		return;
	}
	rc_total_size += E;
	const long edges[] = {1, 2, 3, E - 2, E - 1, E};
	for (size_t i = 0; i < sizeof edges / sizeof edges[0]; i++) {
		if (edges[i] >= 1 && edges[i] <= E) {
			rc_roundtrip_rank(params, edges[i]);
		}
	}
	for (int i = 0; i < RC_ROUNDTRIP_RANDOM_RANKS; i++) {
		rc_roundtrip_rank(params, rc_random_rank(E));
	}
}

/* -------------------------------------------------------------------------
 * RC_BENCH (with RC_ROUNDTRIP): run time of the inversion, for
 * bench/solver/. For each large parameter set, the round trip above is
 * checked (untimed), then RC_BENCH_RANKS random ranks are fully inverted
 * (every dimension) 5 times; the best time per inversion is printed, with
 * the number of closed-form fallbacks per inversion.
 * ---------------------------------------------------------------------- */
#ifdef RC_BENCH
#include <time.h>
#ifndef RC_BENCH_RANKS
#define RC_BENCH_RANKS 100000
#endif
#define RC_BENCH_REPS 5

static double rc_now(void) {
	struct timespec t;
	clock_gettime(CLOCK_MONOTONIC, &t);
	return (double)t.tv_sec + (double)t.tv_nsec * 1e-9;
}

static void rc_bench(const long *params) {
	long failures0 = rc_failures, fallbacks0 = rc_fallbacks;
	rc_check_roundtrip(params);
	long rt_fail = rc_failures - failures0;
	long rt_fallbacks = rc_fallbacks - fallbacks0;

	long args[RC_MAX_ARGS];
	int n = rc_args(args, NULL, 0, params, NULL, 0);
	long E = rc_call(RC_EHRHART, n, args);
	long *pcs = malloc(sizeof(long) * RC_BENCH_RANKS);
	if (!pcs) {
		fprintf(stderr, "rank-check: out of memory\n");
		exit(2);
	}
	for (int i = 0; i < RC_BENCH_RANKS; i++) {
		pcs[i] = rc_random_rank(E);
	}

	volatile long sink = 0;
	double best = 1e30;
	long rep_fallbacks = -1;
	for (int rep = 0; rep < RC_BENCH_REPS; rep++) {
		long fb0 = rc_fallbacks;
		double t0 = rc_now();
		for (int i = 0; i < RC_BENCH_RANKS; i++) {
			long prefix[NDIM + 1];
			prefix[0] = pcs[i];
			for (int d = 0; d < NDIM; d++) {
				int m = rc_args(args, prefix, d + 1, params, NULL, 0);
				prefix[d + 1] = rc_call(RC_TRAHRHE[d], m, args);
			}
			sink += prefix[NDIM];
		}
		double t = rc_now() - t0;
		if (t < best) {
			best = t;
		}
		if (rep_fallbacks < 0) {
			rep_fallbacks = rc_fallbacks - fb0;
		}
	}
	(void)sink;

	printf("BENCH params=");
	for (int i = 0; i < NPARAM; i++) {
		printf("%s%ld", i ? "," : "", params[i]);
	}
	printf(" E=%ld ns=%.1f fallback_per_inv=%.4f rt_fail=%ld "
		   "rt_fallbacks=%ld\n",
		   E, best * 1e9 / RC_BENCH_RANKS,
		   (double)rep_fallbacks / RC_BENCH_RANKS, rt_fail, rt_fallbacks);
	free(pcs);
}
#endif /* RC_BENCH */
#endif /* RC_ROUNDTRIP */

/* -------------------------------------------------------------------------
 * RC_BENCH with tiling (TRAHRHE_TILE >= 1, without RC_ROUNDTRIP): run time
 * of the level functions <D_L>_trahrhe_<D_L>, for bench/solver/. No
 * enumeration: for each large parameter set, RC_BENCH_PATHS random tile
 * paths are drawn as a user program tiles (see rc_check_tiled), with
 * RC_BENCH_TILES tiles per level: at level L, inside the box of the tiles of
 * the enclosing levels, the lower and upper bounds of a random tile are
 * computed with <D_L>_trahrhe_<D_L>, and that tile is the box of level L + 1.
 * The calls are recorded, then replayed per level RC_BENCH_REPS times; the
 * best time per call is printed with the fallbacks per call. The checksum
 * hashes every tile bound: headers with and without -n of the same domain
 * must print the same one.
 * ---------------------------------------------------------------------- */
#if defined(RC_BENCH) && TRAHRHE_TILE >= 1
#if defined(RC_ROUNDTRIP) || defined(RC_TILED_EXECUTION)
#error "RC_BENCH with tiling excludes RC_ROUNDTRIP and RC_TILED_EXECUTION"
#endif
#include <time.h>
#ifndef RC_BENCH_PATHS
#define RC_BENCH_PATHS 20000
#endif
#ifndef RC_BENCH_TILES
#define RC_BENCH_TILES 16
#endif
#define RC_BENCH_REPS 5

static unsigned long long rc_bt_lcg = 0x9E3779B97F4A7C15ULL;

/**
 * @brief deterministic value in [0, n)
 * @param n Upper bound (n >= 1).
 * @return The value.
 */
static long rc_bt_random(long n) {
	rc_bt_lcg = rc_bt_lcg * 6364136223846793005ULL + 1442695040888963407ULL;
	return (long)((rc_bt_lcg >> 1) % (unsigned long long)n);
}

static double rc_bt_now(void) {
	struct timespec t;
	clock_gettime(CLOCK_MONOTONIC, &t);
	return (double)t.tv_sec + (double)t.tv_nsec * 1e-9;
}

typedef struct {
	long args[RC_MAX_ARGS];
	int n;
} rc_bt_call;

typedef struct {
	rc_bt_call *data;
	size_t n, cap;
} rc_bt_calls;

/**
 * @brief record the call <D_L>_trahrhe_<D_L>(pc, params, bounds) and evaluate
 * it
 * @param L The level.
 * @param rec The recorded calls of level L.
 * @param pc The rank.
 * @param params The parameters.
 * @param bounds The 2 * L tile bounds of the enclosing levels.
 * @return The value of the dimension of level L.
 */
static long rc_bt_trahrhe(int L, rc_bt_calls *rec, long pc,
						  const long *params, const long *bounds) {
	if (rec->n == rec->cap) {
		rec->cap = rec->cap ? 2 * rec->cap : 1024;
		rec->data = realloc(rec->data, rec->cap * sizeof *rec->data);
		if (!rec->data) {
			fprintf(stderr, "rank-check: out of memory\n");
			exit(2);
		}
	}
	rc_bt_call *c = &rec->data[rec->n++];
	long prefix[1] = {pc};
	c->n = rc_args(c->args, prefix, 1, params, bounds, 2 * L);
	return rc_call(RC_LEVELS[L].trahrhe, c->n, c->args);
}

static void rc_bench_tiled(const long *params) {
	rc_bt_calls rec[TRAHRHE_TILE] = {0};
	unsigned long long checksum = 1469598103934665603ULL; /* FNV-1a */

	for (int p = 0; p < RC_BENCH_PATHS; p++) {
		long bounds[2 * NDIM] = {0};
		for (int L = 0; L < TRAHRHE_TILE; L++) {
			long args[RC_MAX_ARGS];
			int n = rc_args(args, NULL, 0, params, bounds, 2 * L);
			long total = rc_call(RC_LEVELS[L].ehrhart, n, args);
			if (total <= 0) {
				break;
			}
			long vol = (total + RC_BENCH_TILES - 1) / RC_BENCH_TILES;
			long t = rc_bt_random((total + vol - 1) / vol);
			long lb = rc_bt_trahrhe(L, &rec[L], t * vol + 1, params, bounds);
			long ub = (t + 1) * vol >= total
						  ? rc_bt_trahrhe(L, &rec[L], total, params, bounds)
						  : rc_bt_trahrhe(L, &rec[L], (t + 1) * vol + 1, params,
										  bounds) - 1;
			checksum = (checksum ^ (unsigned long long)lb) * 1099511628211ULL;
			checksum = (checksum ^ (unsigned long long)ub) * 1099511628211ULL;
			if (lb > ub) {
				break; /* empty tile */
			}
			bounds[2 * L] = lb;
			bounds[2 * L + 1] = ub;
		}
	}

	for (int L = 0; L < TRAHRHE_TILE; L++) {
		if (rec[L].n == 0) {
			continue;
		}
		volatile long sink = 0;
		double best = 1e30;
		long rep_fallbacks = -1;
		for (int rep = 0; rep < RC_BENCH_REPS; rep++) {
			long fb0 = rc_fallbacks;
			double t0 = rc_bt_now();
			for (size_t i = 0; i < rec[L].n; i++) {
				sink += rc_call(RC_LEVELS[L].trahrhe, rec[L].data[i].n,
								rec[L].data[i].args);
			}
			double t = rc_bt_now() - t0;
			if (t < best) {
				best = t;
			}
			if (rep_fallbacks < 0) {
				rep_fallbacks = rc_fallbacks - fb0;
			}
		}
		(void)sink;
		printf("BENCHT params=");
		for (int i = 0; i < NPARAM; i++) {
			printf("%s%ld", i ? "," : "", params[i]);
		}
		printf(" level=%d dim=%s calls=%zu ns=%.1f fallback_per_call=%.4f "
			   "checksum=%016llx\n",
			   L, RC_LEVELS[L].dim, rec[L].n, best * 1e9 / (double)rec[L].n,
			   (double)rep_fallbacks / (double)rec[L].n, checksum);
		free(rec[L].data);
	}
}
#endif /* RC_BENCH && TRAHRHE_TILE >= 1 */

static void enumerate(const long *p, rc_points *out);

static long rc_total_points = 0;

static void rc_check_params(const long *params) {
	rc_points pts = {0};
	enumerate(params, &pts);
	if (pts.n == 0) {
		fprintf(stderr, "rank-check: test bug: empty domain for a parameter "
						"set; choose parameters giving a non-empty domain\n");
		exit(2);
	}
	rc_check_loop_order(&pts);
	rc_total_points += (long)pts.n;

#ifdef RC_TILED_EXECUTION
	rc_check_tiled(params, &pts);
#else
	rc_check_full_domain(params, &pts);
#if TRAHRHE_TILE >= 2
	for (int L = 1; L < TRAHRHE_TILE; L++) {
		rc_check_level(L, params, &pts);
	}
#endif
#endif
	free(pts.data);
}

#if TRAHRHE_TILE >= 2
#define RC_SLICES rc_slices_checked
#else
#define RC_SLICES 0L
#endif

#ifdef RC_EXPECT_NO_FALLBACK
/** @brief this mode is declared with exact closed forms: never fall back */
#define RC_CHECK_NO_FALLBACK()                                                 \
	do {                                                                       \
		if (rc_fallbacks != 0) {                                               \
			fprintf(stderr, "FAIL: %ld closed-form fallbacks, expected none\n", \
					rc_fallbacks);                                             \
			rc_failures++;                                                     \
		}                                                                      \
	} while (0)
#else
#define RC_CHECK_NO_FALLBACK() ((void)0)
#endif

#if defined(RC_ROUNDTRIP)
#define RC_SETS LARGE_PARAM_SETS
#ifdef RC_BENCH
#define RC_CHECK_SET rc_bench
#else
#define RC_CHECK_SET rc_check_roundtrip
#endif
#define RC_PRINT_SUMMARY(nsets)                                                \
	printf("roundtrip-check: %zu parameter sets, %ld points in all, %ld "      \
		   "ranks, %ld checks, %ld failures, %ld closed-form fallbacks\n",     \
		   (nsets), rc_total_size, rc_ranks_checked, rc_checks, rc_failures,   \
		   rc_fallbacks)
#elif defined(RC_BENCH)
#define RC_SETS LARGE_PARAM_SETS
#define RC_CHECK_SET rc_bench_tiled
#define RC_PRINT_SUMMARY(nsets)                                                \
	printf("bench-tiled (tile=%d): %zu parameter sets, %ld closed-form "       \
		   "fallbacks\n",                                                      \
		   TRAHRHE_TILE, (nsets), rc_fallbacks)
#elif defined(RC_TILED_EXECUTION)
#define RC_PRINT_SUMMARY(nsets)                                                \
	printf("tiled-check (tile=%d): %zu parameter sets, %ld points, %ld "       \
		   "tiles (%ld empty), %ld checks, %ld failures, %ld closed-form "     \
		   "fallbacks\n",                                                      \
		   TRAHRHE_TILE, (nsets), rc_total_points, rc_tiles, rc_empty_tiles,   \
		   rc_checks, rc_failures, rc_fallbacks)
#else
#define RC_PRINT_SUMMARY(nsets)                                                \
	printf("rank-check (tile=%d): %zu parameter sets, %ld points, %ld "        \
		   "slices, %ld checks, %ld failures, %ld closed-form fallbacks\n",    \
		   TRAHRHE_TILE, (nsets), rc_total_points, RC_SLICES, rc_checks,       \
		   rc_failures, rc_fallbacks)
#endif

#ifndef RC_SETS
#define RC_SETS PARAM_SETS
#define RC_CHECK_SET rc_check_params
#endif

#define RC_MAIN()                                                              \
	int main(void) {                                                           \
		atexit(rc_atexit);                                                     \
		size_t nsets = sizeof(RC_SETS) / sizeof(RC_SETS[0]);                   \
		for (size_t s = 0; s < nsets; s++) {                                   \
			RC_CHECK_SET(RC_SETS[s]);                                          \
		}                                                                      \
		RC_PRINT_SUMMARY(nsets);                                               \
		RC_CHECK_NO_FALLBACK();                                                \
		return rc_failures == 0 ? 0 : 1;                                       \
	}

#endif /* TRAHRHE_RANK_CHECK_H */
