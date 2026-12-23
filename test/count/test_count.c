/**
 * @file
 * The counter of the build (TRAHRHE_COUNT_BACKEND: interp or polylib)
 * against barvinok (lib/trahrhe/count/).
 *
 * Usage: trahrhe-test-count <domain>
 *
 * Every set whose cardinality trahrhe computes for <domain> is counted with
 * both backends: the domain, its tiling domains (every level) and the ranking
 * domains of all of them. The results must have the same domain space and the
 * same value at the integer param points of a box over the params where the
 * set is not empty. The time of each backend is printed.
 */
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#include <isl/ctx.h>
#include <isl/ilp.h>
#include <isl/point.h>
#include <isl/polynomial.h>
#include <isl/set.h>
#include <isl/space.h>
#include <isl/val.h>

#include <trahrhe/count/count.h>
#include <trahrhe/domain/domain.h>

/* points enumerated in the box, and evaluated among them */
#define MAX_POINTS 200000
#define MAX_EVALS 1500

static int failures = 0;
static double total_barvinok = 0, total_other = 0;

static double now(void) {
	struct timespec ts;
	clock_gettime(CLOCK_MONOTONIC, &ts);
	return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

typedef struct {
	isl_point **p;
	int n;
} points_t;

static isl_stat collect(__isl_take isl_point *pnt, void *user) {
	points_t *pts = user;
	if (pts->n >= MAX_POINTS) {
		isl_point_free(pnt);
		return isl_stat_error; /* stop */
	}
	pts->p[pts->n++] = pnt;
	return isl_stat_ok;
}

/* width of the box of each param, by number of params */
static int box_width(int m) {
	if (m <= 2) {
		return 14;
	}
	if (m <= 3) {
		return 9;
	}
	if (m <= 5) {
		return 5;
	}
	return 3;
}

static void check(const char *what, __isl_take isl_set *set) {
	if (set == NULL) {
		fprintf(stderr, "%s: no set\n", what);
		failures++;
		return;
	}
	isl_ctx *ctx = isl_set_get_ctx(set);
	double t0 = now();
	isl_pw_qpolynomial *ref = trahrhe_set_card_barvinok(isl_set_copy(set));
	double t1 = now();
	isl_pw_qpolynomial *got = trahrhe_set_card(isl_set_copy(set));
	double t2 = now();
	total_barvinok += t1 - t0;
	total_other += t2 - t1;

	bool ok = ref != NULL && got != NULL;
	if (got == NULL) {
		fprintf(stderr, "%s: the counter failed\n", what);
	}
	isl_space *space = NULL;
	if (ok) {
		space = isl_pw_qpolynomial_get_domain_space(ref);
		isl_space *other = isl_pw_qpolynomial_get_domain_space(got);
		if (isl_space_is_equal(space, other) != isl_bool_true) {
			fprintf(stderr, "%s: different domain spaces\n", what);
			ok = false;
		}
		isl_space_free(other);
	}

	/* the params where the set is not empty, as set dims, in a box */
	int m = isl_set_dim(set, isl_dim_param);
	isl_set *box = isl_set_from_params(isl_set_params(isl_set_copy(set)));
	box = isl_set_move_dims(box, isl_dim_set, 0, isl_dim_param, 0, m);
	/* around a point of it found param by param (each at its minimum
	 * given the previous ones, -2 when unbounded below) */
	int w = box_width(m);
	isl_set *probe = isl_set_copy(box);
	for (int j = 0; j < m; j++) {
		isl_val *lo = isl_set_dim_min_val(isl_set_copy(probe), j);
		long l = -2;
		if (lo != NULL && isl_val_is_int(lo)) {
			l = isl_val_get_num_si(lo);
		} else {
			isl_val_free(lo);
			lo = isl_val_int_from_si(ctx, l);
			probe = isl_set_lower_bound_si(probe, isl_dim_set, j, (int)l);
			isl_val_free(isl_set_dim_min_val(isl_set_copy(probe), j));
		}
		probe = isl_set_fix_val(probe, isl_dim_set, j, lo);
		box = isl_set_lower_bound_si(box, isl_dim_set, j, (int)(l - 1));
		box = isl_set_upper_bound_si(box, isl_dim_set, j, (int)(l + w));
	}
	isl_set_free(probe);
	points_t pts = {.p = calloc(MAX_POINTS, sizeof(isl_point *)), .n = 0};
	isl_set_foreach_point(box, collect, &pts);
	isl_set_free(box);

	int stride = pts.n > MAX_EVALS ? pts.n / MAX_EVALS : 1;
	int nevals = 0, nonzero = 0;
	for (int i = 0; ok && i < pts.n; i += stride) {
		isl_point *pnt = isl_point_zero(isl_space_copy(space));
		for (int j = 0; j < m; j++) {
			pnt = isl_point_set_coordinate_val(
				pnt, isl_dim_param, j,
				isl_point_get_coordinate_val(pts.p[i], isl_dim_set, j));
		}
		isl_val *a = isl_pw_qpolynomial_eval(isl_pw_qpolynomial_copy(ref),
											 isl_point_copy(pnt));
		isl_val *b = isl_pw_qpolynomial_eval(isl_pw_qpolynomial_copy(got), pnt);
		nevals++;
		if (a != NULL && !isl_val_is_zero(a)) {
			nonzero++;
		}
		if (a == NULL || b == NULL || !isl_val_eq(a, b)) {
			char *ps = isl_point_to_str(pts.p[i]);
			fprintf(stderr, "%s: at %s barvinok gives ", what, ps);
			free(ps);
			isl_val_dump(a);
			fprintf(stderr, "  the counter gives ");
			isl_val_dump(b);
			ok = false;
		}
		isl_val_free(a);
		isl_val_free(b);
	}
	for (int i = 0; i < pts.n; i++) {
		isl_point_free(pts.p[i]);
	}
	free(pts.p);

	if (ok && nonzero == 0 && m > 0) {
		fprintf(stderr, "%s: no point with a non-zero count was checked\n",
				what);
		ok = false;
	}
	printf("%-12s %2d params, %4d points (%4d non-zero), barvinok %8.3fs, "
		   "counter %8.3fs: %s\n",
		   what, m, nevals, nonzero, t1 - t0, t2 - t1, ok ? "ok" : "FAILED");
	if (!ok) {
		failures++;
	}
	isl_space_free(space);
	isl_pw_qpolynomial_free(ref);
	isl_pw_qpolynomial_free(got);
	isl_set_free(set);
}

int main(int argc, char **argv) {
	if (argc != 2) {
		fprintf(stderr, "usage: %s <domain>\n", argv[0]);
		return 2;
	}
	isl_ctx *ctx = isl_ctx_alloc();
	isl_set *domain = isl_set_read_from_str(ctx, argv[1]);
	if (domain == NULL) {
		fprintf(stderr, "invalid domain\n");
		isl_ctx_free(ctx);
		return 2;
	}

	check("ehrhart", isl_set_copy(domain));
	check("ranking", trahrhe_ranking_domain(isl_set_copy(domain)));
	int n = isl_set_dim(domain, isl_dim_set);
	for (int level = 1; level < n; level++) {
		char what[32];
		isl_set *tiling = trahrhe_tiling_domain(isl_set_copy(domain), level);
		snprintf(what, sizeof(what), "ehrhart-t%d", level);
		check(what, isl_set_copy(tiling));
		snprintf(what, sizeof(what), "ranking-t%d", level);
		check(what, trahrhe_ranking_domain(tiling));
	}
	printf("total: barvinok %.3fs, counter %.3fs\n", total_barvinok,
		   total_other);

	isl_set_free(domain);
	isl_ctx_free(ctx);
	return failures == 0 ? 0 : 1;
}
