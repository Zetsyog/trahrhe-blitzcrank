/*
 * Tests of the public library API (include/trahrhe/trahrhe.h).
 * Run it under valgrind or a sanitizer build to also catch leaks.
 */
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <isl/ctx.h>
#include <isl/point.h>
#include <isl/polynomial.h>
#include <isl/set.h>
#include <isl/val.h>

#include <trahrhe/trahrhe.h>

static int failures = 0;

#define CHECK(cond)                                                            \
	do {                                                                       \
		if (!(cond)) {                                                         \
			fprintf(stderr, "%s:%d: CHECK failed: %s\n", __FILE__, __LINE__,   \
					#cond);                                                    \
			failures++;                                                        \
		}                                                                      \
	} while (0)

static const char *TRI3 = "[N]->{[i,j,k]: 0<=i<N and 0<=j<=i and 0<=k<=j}";
static const char *RECT2 = "[N, M] -> { [i, j] : 0 <= i < N and 0 <= j < M }";

/* Evaluate a parametric polynomial at the given parameter values */
static long eval_params(isl_ctx *ctx, isl_pw_qpolynomial *pwqp,
						const char *params) {
	isl_set *s = isl_set_read_from_str(ctx, params);
	isl_point *pt = isl_set_sample_point(s);
	isl_val *v = isl_pw_qpolynomial_eval(isl_pw_qpolynomial_copy(pwqp), pt);
	long r = isl_val_get_num_si(v);
	isl_val_free(v);
	return r;
}

static void free_exprs(char **exprs, size_t n) {
	if (exprs == NULL) {
		return;
	}
	for (size_t i = 0; i < n; i++) {
		free(exprs[i]);
	}
	free(exprs);
}

static trahrhe_context_t *new_context(void) {
	trahrhe_context_t *ctx = trahrhe_context_alloc();
	trahrhe_context_set_verbosity(ctx, TRAHRHE_VERBOSITY_NONE);
	return ctx;
}

/* Basic computation: Ehrhart polynomial counts the points */
static void test_ehrhart_values(void) {
	trahrhe_context_t *ctx = new_context();
	trahrhe_context_parse_input_domain(ctx, (char *)TRI3);

	size_t n = 0;
	isl_pw_qpolynomial **e = trahrhe_get_ehrhart_polynomials(ctx, &n);
	CHECK(e != NULL);
	CHECK(n == 1);
	if (e != NULL && n == 1) {
		isl_ctx *ictx = trahrhe_context_get_isl_ctx(ctx);
		/* N(N+1)(N+2)/6 */
		CHECK(eval_params(ictx, e[0], "[N] -> { : N = 1 }") == 1);
		CHECK(eval_params(ictx, e[0], "[N] -> { : N = 4 }") == 20);
		CHECK(eval_params(ictx, e[0], "[N] -> { : N = 10 }") == 220);
	}

	size_t nr = 0;
	isl_pw_qpolynomial **r = trahrhe_get_ranking_polynomials(ctx, &nr);
	CHECK(r != NULL);
	CHECK(nr == 1);

	/* results are cached: same pointers on the second call */
	size_t n2 = 0;
	CHECK(trahrhe_get_ehrhart_polynomials(ctx, &n2) == e);
	CHECK(n2 == n);

	trahrhe_context_free(ctx);
}

/* Replacing the input domain must drop every cached result (no stale data,
 * no leak) */
static void test_reset_domain(size_t tile_level) {
	trahrhe_context_t *ctx = new_context();
	isl_ctx *ictx = trahrhe_context_get_isl_ctx(ctx);
	trahrhe_context_set_tile_level(ctx, tile_level);

	trahrhe_context_parse_input_domain(ctx, (char *)TRI3);
	size_t n = 0, nr = 0, nexpr = 0;
	CHECK(trahrhe_get_ehrhart_polynomials(ctx, &n) != NULL);
	CHECK(trahrhe_get_ranking_polynomials(ctx, &nr) != NULL);
	char **exprs = trahrhe_get_inverted_polynomials_expr(ctx, &nexpr);
	CHECK(exprs != NULL);
	free_exprs(exprs, nexpr);

	/* switch to a 2D domain */
	trahrhe_context_parse_input_domain(ctx, (char *)RECT2);
	isl_pw_qpolynomial **e = trahrhe_get_ehrhart_polynomials(ctx, &n);
	CHECK(e != NULL);
	CHECK(n == (tile_level > 0 ? tile_level : 1));
	if (e != NULL) {
		CHECK(eval_params(ictx, e[0], "[N, M] -> { : N = 3 and M = 5 }") ==
			  15);
	}
	isl_pw_qpolynomial **r = trahrhe_get_ranking_polynomials(ctx, &nr);
	CHECK(r != NULL);
	CHECK(nr == n);

	/* and back again */
	trahrhe_context_parse_input_domain(ctx, (char *)TRI3);
	e = trahrhe_get_ehrhart_polynomials(ctx, &n);
	CHECK(e != NULL);
	if (e != NULL) {
		CHECK(eval_params(ictx, e[0], "[N] -> { : N = 4 }") == 20);
	}

	trahrhe_context_free(ctx);
}

/* Getters return what setters stored */
static void test_getters(void) {
	trahrhe_context_t *ctx = new_context();
	CHECK(trahrhe_context_get_verbosity(ctx) == TRAHRHE_VERBOSITY_NONE);
	trahrhe_context_set_tile_level(ctx, 2);
	CHECK(trahrhe_context_get_tile_level(ctx) == 2);
	trahrhe_context_use_dichotomy(ctx, false);
	CHECK(trahrhe_context_get_use_dichotomy(ctx) == false);
	CHECK(trahrhe_context_get_isl_ctx(ctx) != NULL);

	trahrhe_context_parse_input_domain(ctx, (char *)RECT2);
	isl_set *d = trahrhe_context_get_input_domain(ctx);
	CHECK(d != NULL);
	if (d != NULL) {
		CHECK(isl_set_dim(d, isl_dim_set) == 2);
		CHECK(isl_set_dim(d, isl_dim_param) == 2);
		isl_set_free(d);
	}
	trahrhe_context_free(ctx);
}

/* Errors are reported, never crash (asserts are compiled out in Release) */
static void test_errors(void) {
	trahrhe_context_t *ctx = new_context();
	size_t n = 42;

	/* nothing computed without a domain */
	CHECK(trahrhe_get_ehrhart_polynomials(ctx, &n) == NULL);
	CHECK(n == 0);
	CHECK(trahrhe_get_ranking_polynomials(ctx, &n) == NULL);
	CHECK(trahrhe_get_inverted_polynomials_expr(ctx, &n) == NULL);

	/* invalid domain string: error, previous domain kept */
	CHECK(trahrhe_context_parse_input_domain(ctx, "not a domain") != 0);
	CHECK(trahrhe_context_parse_input_domain(ctx, RECT2) == 0);
	CHECK(trahrhe_context_parse_input_domain(ctx, "{ [i] : ") != 0);
	isl_set *d = trahrhe_context_get_input_domain(ctx);
	CHECK(d != NULL && isl_set_dim(d, isl_dim_set) == 2);
	isl_set_free(d);

	/* tile level deeper than the domain */
	trahrhe_context_set_tile_level(ctx, 3);
	n = 42;
	CHECK(trahrhe_get_ehrhart_polynomials(ctx, &n) == NULL);
	CHECK(n == 0);
	CHECK(trahrhe_get_inverted_polynomials_expr(ctx, &n) == NULL);
	char *exprs[2] = {NULL, NULL};
	CHECK(trahrhe_generate_header(ctx, stderr, 2, exprs) != 0);

	/* and it recovers once the tile level is valid again */
	trahrhe_context_set_tile_level(ctx, 2);
	CHECK(trahrhe_get_ehrhart_polynomials(ctx, &n) != NULL);
	CHECK(n == 2);

	/* NULL arguments */
	CHECK(trahrhe_get_ehrhart_polynomials(NULL, &n) == NULL);
	CHECK(trahrhe_get_ehrhart_polynomials(ctx, NULL) == NULL);
	CHECK(trahrhe_context_parse_input_domain(NULL, TRI3) != 0);
	CHECK(trahrhe_context_parse_input_domain(ctx, NULL) != 0);

	trahrhe_context_free(ctx);
}

/* Exact inversion (-n) of a domain whose ranking polynomial has periodic
 * coefficients cannot be computed: the library must report it, not exit */
static void test_exact_inversion_error(void) {
	trahrhe_context_t *ctx = new_context();
	trahrhe_context_use_dichotomy(ctx, false);
	CHECK(trahrhe_context_parse_input_domain(
			  ctx, "{[x,y,z]: 0<=x<=2*10-1 and floord(x+1,2)<=y<=floord(x+2*26-2,"
				   "2) and floord(x+1,2)<=z<=floord(x+2*20-2,2)}") == 0);
	size_t n = 42;
	char **exprs = trahrhe_get_inverted_polynomials_expr(ctx, &n);
	CHECK(exprs == NULL);
	CHECK(n == 0);
	free_exprs(exprs, n);

	/* the context is still usable, with dichotomy */
	trahrhe_context_use_dichotomy(ctx, true);
	exprs = trahrhe_get_inverted_polynomials_expr(ctx, &n);
	CHECK(exprs != NULL);
	CHECK(n == 3);
	free_exprs(exprs, n);
	trahrhe_context_free(ctx);
}

/* Changing options after a computation must not return stale results */
static void test_options_invalidate(void) {
	trahrhe_context_t *ctx = new_context();
	trahrhe_context_parse_input_domain(ctx, TRI3);
	size_t n = 0;
	CHECK(trahrhe_get_ehrhart_polynomials(ctx, &n) != NULL);
	CHECK(n == 1);
	trahrhe_context_set_tile_level(ctx, 3);
	CHECK(trahrhe_get_ehrhart_polynomials(ctx, &n) != NULL);
	CHECK(n == 3);
	CHECK(trahrhe_get_ranking_polynomials(ctx, &n) != NULL);
	CHECK(n == 3);
	trahrhe_context_free(ctx);
}

int main(void) {
	test_errors();
	test_options_invalidate();
	test_exact_inversion_error();
	test_ehrhart_values();
	test_reset_domain(0);
	test_reset_domain(2);
	test_getters();

	if (failures) {
		fprintf(stderr, "%d check(s) failed\n", failures);
		return EXIT_FAILURE;
	}
	printf("all API tests passed\n");
	return EXIT_SUCCESS;
}
