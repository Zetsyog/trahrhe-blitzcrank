/*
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
 */
#ifndef TRAHRHE_RANK_CHECK_H
#define TRAHRHE_RANK_CHECK_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Count the calls where an exact closed form (-n) was wrong or missing and
 * the generated code fell back to the dichotomic search */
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
	long *data; /* n * NDIM longs */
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

/* Called from the innermost loop body of the domain file */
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

/* Build `prefix..., params...` into args, return the count */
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

/* Full-domain check: level 0 (or the whole thing when there is no tiling) */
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
/* Distinct values taken by dimension d over all points, subsampled */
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

/* Reorder point x for level L: x_L first, then the other dims in order */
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

	rc_check_full_domain(params, &pts);
#if TRAHRHE_TILE >= 2
	for (int L = 1; L < TRAHRHE_TILE; L++) {
		rc_check_level(L, params, &pts);
	}
#endif
	free(pts.data);
}

#if TRAHRHE_TILE >= 2
#define RC_SLICES rc_slices_checked
#else
#define RC_SLICES 0L
#endif

#ifdef RC_EXPECT_NO_FALLBACK
/* this mode is declared with exact closed forms: never fall back */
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

#define RC_MAIN()                                                              \
	int main(void) {                                                           \
		atexit(rc_atexit);                                                     \
		size_t nsets = sizeof(PARAM_SETS) / sizeof(PARAM_SETS[0]);             \
		for (size_t s = 0; s < nsets; s++) {                                   \
			rc_check_params(PARAM_SETS[s]);                                    \
		}                                                                      \
		printf("rank-check (tile=%d): %zu parameter sets, %ld points, "        \
			   "%ld slices, %ld checks, %ld failures, %ld closed-form "     \
			   "fallbacks\n",                                             \
			   TRAHRHE_TILE, nsets, rc_total_points, RC_SLICES, rc_checks,     \
			   rc_failures, rc_fallbacks); \
		RC_CHECK_NO_FALLBACK();                                                \
		return rc_failures == 0 ? 0 : 1;                                       \
	}

#endif /* TRAHRHE_RANK_CHECK_H */
