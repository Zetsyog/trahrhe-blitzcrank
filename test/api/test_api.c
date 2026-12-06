/**
 * @file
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

/**
 * @brief Evaluate a parametric polynomial at the given parameter values
 * @param ctx The isl context.
 * @param pwqp The polynomial.
 * @param params Parameter set in isl format, e.g. "[N] -> { : N = 4 }".
 * @return The value at a point of that set.
 */
static long eval_params(isl_ctx *ctx, isl_pw_qpolynomial *pwqp,
						const char *params) {
	isl_set *s = isl_set_read_from_str(ctx, params);
	isl_point *pt = isl_set_sample_point(s);
	isl_val *v = isl_pw_qpolynomial_eval(isl_pw_qpolynomial_copy(pwqp), pt);
	long r = isl_val_get_num_si(v);
	isl_val_free(v);
	return r;
}

static trahrhe_context_t *new_context(void) {
	trahrhe_context_t *ctx = trahrhe_context_alloc();
	trahrhe_context_set_verbosity(ctx, TRAHRHE_VERBOSITY_NONE);
	return ctx;
}

/** @brief Basic computation: Ehrhart polynomial counts the points */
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

/**
 * @brief Replacing the input domain must drop every cached result (no stale
 * data, no leak)
 * @param tile_level Tile level of the context.
 */
static void test_reset_domain(size_t tile_level) {
	trahrhe_context_t *ctx = new_context();
	isl_ctx *ictx = trahrhe_context_get_isl_ctx(ctx);
	trahrhe_context_set_tile_level(ctx, tile_level);

	trahrhe_context_parse_input_domain(ctx, (char *)TRI3);
	size_t n = 0, nr = 0;
	CHECK(trahrhe_get_ehrhart_polynomials(ctx, &n) != NULL);
	CHECK(trahrhe_get_ranking_polynomials(ctx, &nr) != NULL);
	trahrhe_expr_list_t *exprs = trahrhe_get_inverted_polynomials_expr(ctx);
	CHECK(exprs != NULL);
	trahrhe_expr_list_free(exprs);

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

/** @brief Getters return what setters stored */
static void test_getters(void) {
	trahrhe_context_t *ctx = new_context();
	CHECK(trahrhe_context_get_verbosity(ctx) == TRAHRHE_VERBOSITY_NONE);
	trahrhe_context_set_tile_level(ctx, 2);
	CHECK(trahrhe_context_get_tile_level(ctx) == 2);
	trahrhe_context_use_dichotomy(ctx, false);
	CHECK(trahrhe_context_get_use_dichotomy(ctx) == false);
	CHECK(trahrhe_context_get_isl_ctx(ctx) != NULL);
	CHECK(trahrhe_context_get_gen_header_level(ctx) == -1);
	trahrhe_context_set_gen_header_level(ctx, 1);
	CHECK(trahrhe_context_get_gen_header_level(ctx) == 1);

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

/**
 * @brief Errors are reported, never crash (asserts are compiled out in Release)
 */
static void test_errors(void) {
	trahrhe_context_t *ctx = new_context();
	size_t n = 42;

	/* nothing computed without a domain */
	CHECK(trahrhe_get_ehrhart_polynomials(ctx, &n) == NULL);
	CHECK(n == 0);
	CHECK(trahrhe_get_ranking_polynomials(ctx, &n) == NULL);
	CHECK(trahrhe_get_inverted_polynomials_expr(ctx) == NULL);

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
	CHECK(trahrhe_get_inverted_polynomials_expr(ctx) == NULL);
	CHECK(trahrhe_generate_header(ctx, stderr, NULL) != 0);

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

/**
 * @brief Exact inversion (-n) of a domain whose ranking polynomial has periodic
 * coefficients cannot be computed: the library must report it, not exit
 */
static void test_exact_inversion_error(void) {
	trahrhe_context_t *ctx = new_context();
	trahrhe_context_use_dichotomy(ctx, false);
	CHECK(trahrhe_context_parse_input_domain(
			  ctx, "{[x,y,z]: 0<=x<=2*10-1 and floord(x+1,2)<=y<=floord(x+2*26-2,"
				   "2) and floord(x+1,2)<=z<=floord(x+2*20-2,2)}") == 0);
	trahrhe_expr_list_t *exprs = trahrhe_get_inverted_polynomials_expr(ctx);
	CHECK(exprs == NULL);

	/* the context is still usable, with dichotomy */
	trahrhe_context_use_dichotomy(ctx, true);
	exprs = trahrhe_get_inverted_polynomials_expr(ctx);
	CHECK(exprs != NULL);
	CHECK(trahrhe_expr_list_size(exprs) == 3);
	trahrhe_expr_list_free(exprs);
	trahrhe_context_free(ctx);
}

/**
 * @brief Dichotomy: one entry per dimension, none has a closed form; the
 * accessors accept NULL and out of range indices
 */
static void test_expr_dichotomy(void) {
	trahrhe_context_t *ctx = new_context();
	trahrhe_context_use_dichotomy(ctx, true);
	CHECK(trahrhe_context_parse_input_domain(ctx, TRI3) == 0);
	trahrhe_expr_list_t *exprs = trahrhe_get_inverted_polynomials_expr(ctx);
	CHECK(exprs != NULL);
	CHECK(trahrhe_expr_list_size(exprs) == 3);
	for (size_t i = 0; i < 4; i++) {
		CHECK(trahrhe_expr_list_get(exprs, i) == NULL);
	}

	CHECK(trahrhe_expr_list_size(NULL) == 0);
	CHECK(trahrhe_expr_list_get(NULL, 0) == NULL);
	CHECK(trahrhe_expr_n_piece(NULL) == 0);
	CHECK(trahrhe_expr_get_piece(NULL, 0) == NULL);
	CHECK(trahrhe_expr_piece_get_rank_min(NULL) == NULL);
	CHECK(trahrhe_expr_piece_get_rank_max(NULL) == NULL);
	CHECK(trahrhe_expr_piece_get_domain(NULL) == NULL);
	CHECK(trahrhe_expr_piece_get_check(NULL) == NULL);
	CHECK(trahrhe_expr_piece_get_value(NULL) == NULL);
	CHECK(trahrhe_expr_piece_get_degree(NULL) == -1);
	CHECK(trahrhe_expr_piece_get_coeff(NULL, 0) == NULL);
	trahrhe_expr_list_free(NULL);

	trahrhe_expr_list_free(exprs);
	trahrhe_context_free(ctx);
}

/**
 * @brief Read a whole stream (rewound) into a string
 * @param f The stream, positioned at its end.
 * @return The content, malloc'd, NULL on error.
 */
static char *read_stream(FILE *f) {
	long size = ftell(f);
	if (size < 0) {
		return NULL;
	}
	rewind(f);
	char *buf = calloc((size_t)size + 1, 1);
	if (buf != NULL && fread(buf, 1, (size_t)size, f) != (size_t)size) {
		free(buf);
		buf = NULL;
	}
	return buf;
}

/**
 * @brief Exact inversion (-n): every dimension has a closed form, the pieces
 * are complete, and generating the header does not modify the expressions
 * @param domain The domain, in isl format.
 * @param params Parameter values for which the domain is not empty, as an
 * isl set.
 */
static void test_expr_exact(const char *domain, const char *params) {
	trahrhe_context_t *ctx = new_context();
	isl_ctx *ictx = trahrhe_context_get_isl_ctx(ctx);
	trahrhe_context_use_dichotomy(ctx, false);
	CHECK(trahrhe_context_parse_input_domain(ctx, domain) == 0);
	trahrhe_expr_list_t *exprs = trahrhe_get_inverted_polynomials_expr(ctx);
	CHECK(exprs != NULL);
	if (exprs == NULL) {
		trahrhe_context_free(ctx);
		return;
	}
	isl_set *d = trahrhe_context_get_input_domain(ctx);
	size_t ndim = (size_t)isl_set_dim(d, isl_dim_set);
	isl_set_free(d);
	CHECK(trahrhe_expr_list_size(exprs) == ndim);

	/* parameter values for which the domain is not empty */
	isl_set *point = isl_set_read_from_str(ictx, params);
	for (size_t i = 0; i < ndim; i++) {
		const trahrhe_expr_t *expr = trahrhe_expr_list_get(exprs, i);
		CHECK(expr != NULL);
		CHECK(trahrhe_expr_n_piece(expr) >= 1);
		CHECK(trahrhe_expr_get_piece(expr, trahrhe_expr_n_piece(expr)) == NULL);
		bool some_domain_contains_point = false;
		for (size_t j = 0; j < trahrhe_expr_n_piece(expr); j++) {
			const trahrhe_expr_piece_t *piece = trahrhe_expr_get_piece(expr, j);
			CHECK(piece != NULL);
			isl_pw_qpolynomial *rank_min =
				trahrhe_expr_piece_get_rank_min(piece);
			isl_pw_qpolynomial *rank_max =
				trahrhe_expr_piece_get_rank_max(piece);
			isl_set *dom = trahrhe_expr_piece_get_domain(piece);
			isl_set *check = trahrhe_expr_piece_get_check(piece);
			const char *value = trahrhe_expr_piece_get_value(piece);
			int degree = trahrhe_expr_piece_get_degree(piece);
			CHECK(rank_min != NULL && rank_max != NULL);
			CHECK(dom != NULL && check != NULL);
			/* either a constant value or a polynomial, never both */
			CHECK(degree >= 0);
			if (degree == 0) {
				CHECK(value != NULL && value[0] != '\0');
				CHECK(trahrhe_expr_piece_get_coeff(piece, 0) == NULL);
			} else {
				CHECK(value == NULL);
				for (int k = 0; k <= degree; k++) {
					const char *coeff = trahrhe_expr_piece_get_coeff(piece, k);
					CHECK(coeff != NULL && coeff[0] != '\0');
				}
				CHECK(trahrhe_expr_piece_get_coeff(piece, degree + 1) == NULL);
				CHECK(trahrhe_expr_piece_get_coeff(piece, -1) == NULL);
			}

			if (i == 0 && dom != NULL) {
				/* the outermost dimension only depends on the parameters */
				isl_set *params_only = isl_set_params(isl_set_copy(dom));
				isl_bool in = isl_set_is_subset(point, params_only);
				isl_set_free(params_only);
				if (in == isl_bool_true) {
					some_domain_contains_point = true;
				}
			}
			isl_pw_qpolynomial_free(rank_min);
			isl_pw_qpolynomial_free(rank_max);
			isl_set_free(dom);
			isl_set_free(check);
		}
		if (i == 0) {
			CHECK(some_domain_contains_point);
		}
	}
	isl_set_free(point);

	/* the header can be generated twice from the same expressions */
	FILE *f1 = tmpfile();
	FILE *f2 = tmpfile();
	CHECK(f1 != NULL && f2 != NULL);
	if (f1 != NULL && f2 != NULL) {
		CHECK(trahrhe_generate_header(ctx, f1, exprs) == 0);
		CHECK(trahrhe_generate_header(ctx, f2, exprs) == 0);
		char *h1 = read_stream(f1);
		char *h2 = read_stream(f2);
		CHECK(h1 != NULL && h2 != NULL);
		if (h1 != NULL && h2 != NULL) {
			CHECK(strstr(h1, "_closed_form") != NULL);
			CHECK(strcmp(h1, h2) == 0);
		}
		free(h1);
		free(h2);
	}
	if (f1 != NULL) {
		fclose(f1);
	}
	if (f2 != NULL) {
		fclose(f2);
	}

	/* expressions computed for another domain are rejected */
	CHECK(trahrhe_context_parse_input_domain(
			  ctx, "[N] -> { [i] : 0 <= i < N }") == 0);
	FILE *devnull = tmpfile();
	if (devnull != NULL) {
		CHECK(trahrhe_generate_header(ctx, devnull, exprs) != 0);
		fclose(devnull);
	}

	/* freed before the context (same isl_ctx) */
	trahrhe_expr_list_free(exprs);
	trahrhe_context_free(ctx);
}

/**
 * @brief Size of what was written to a tmpfile
 * @param f The tmpfile.
 * @return The number of bytes written, -1 on error.
 */
static long written(FILE *f) {
	fflush(f);
	return ftell(f);
}

/** @brief Printing functions: output on success, errors instead of crashes */
static void test_print(void) {
	FILE *f = tmpfile();
	CHECK(f != NULL);
	if (f == NULL) {
		return;
	}

	trahrhe_context_t *ctx = new_context();
	trahrhe_expr_list_t *empty = NULL;

	trahrhe_context_parse_input_domain(ctx, RECT2);
	size_t n = 0;
	isl_pw_qpolynomial **e = trahrhe_get_ehrhart_polynomials(ctx, &n);
	CHECK(e != NULL);
	if (e != NULL) {
		CHECK(trahrhe_print_polynomial(f, e[0], TRAHRHE_POLYNOMIAL_EHRHART) ==
			  0);
		CHECK(written(f) > 0);
		CHECK(trahrhe_print_polynomial(NULL, e[0],
									   TRAHRHE_POLYNOMIAL_EHRHART) != 0);
		CHECK(trahrhe_print_polynomial(f, e[0],
									   (trahrhe_polynomial_type_t)42) != 0);
	}
	CHECK(trahrhe_print_polynomial(f, NULL, TRAHRHE_POLYNOMIAL_RANKING) != 0);

	trahrhe_context_use_dichotomy(ctx, false);
	trahrhe_expr_list_t *exprs = trahrhe_get_inverted_polynomials_expr(ctx);
	CHECK(exprs != NULL);
	if (exprs != NULL) {
		long before = written(f);
		CHECK(trahrhe_print_expr_list(ctx, f, exprs) == 0);
		CHECK(written(f) > before);
		CHECK(trahrhe_print_expr_list(NULL, f, exprs) != 0);
		CHECK(trahrhe_print_expr_list(ctx, NULL, exprs) != 0);

		/* a list computed for another domain */
		trahrhe_context_parse_input_domain(ctx, TRI3);
		CHECK(trahrhe_print_expr_list(ctx, f, exprs) != 0);
	}
	CHECK(trahrhe_print_expr_list(ctx, f, empty) != 0);

	/* a context without an input domain */
	trahrhe_context_t *no_domain = new_context();
	if (exprs != NULL) {
		CHECK(trahrhe_print_expr_list(no_domain, f, exprs) != 0);
	}
	trahrhe_context_free(no_domain);

	trahrhe_expr_list_free(exprs);
	trahrhe_context_free(ctx);
	fclose(f);
}

/** @brief Changing options after a computation must not return stale results */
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

/**
 * @brief trahrhe_generate_maxcut_header() into a string
 * @param domain The domain, in isl format.
 * @param name Prefix of the generated functions.
 * @return The header, malloc'd, NULL on error.
 */
static char *maxcut_header(const char *domain, const char *name) {
	trahrhe_context_t *ctx = new_context();
	char *res = NULL;
	if (domain == NULL ||
		trahrhe_context_parse_input_domain(ctx, (char *)domain) == 0) {
		FILE *f = tmpfile();
		if (f != NULL && trahrhe_generate_maxcut_header(ctx, f, name) == 0) {
			long len = ftell(f);
			res = calloc((size_t)len + 1, 1);
			rewind(f);
			if (fread(res, 1, (size_t)len, f) != (size_t)len) {
				free(res);
				res = NULL;
			}
		}
		if (f != NULL) {
			fclose(f);
		}
	}
	trahrhe_context_free(ctx);
	return res;
}

/** @brief Values are checked against enumeration by the maxcut-* tests */
static void test_maxcut(void) {
	char *h = maxcut_header(RECT2, "mc");
	CHECK(h != NULL);
	if (h != NULL) {
		CHECK(strstr(h, "static inline long int mc_count(long int N, "
						"long int M, long int s, long int t, long int c)") !=
			  NULL);
		CHECK(strstr(h, "static inline long int mc(long int N, long int M, "
						"long int b, long int t)") != NULL);
	}
	free(h);

	/* the names of the header avoid those of the domain */
	h = maxcut_header("[s, t] -> { [c, b] : 0 <= c < s and 0 <= b < t }", "mc");
	CHECK(h != NULL);
	if (h != NULL) {
		CHECK(strstr(h, "mc(long int s, long int t, long int b_, "
						"long int t_)") != NULL);
		CHECK(strstr(h, "mc_count(long int s, long int t, long int s_, "
						"long int t_, long int c_)") != NULL);
	}
	free(h);

	/* errors */
	CHECK(maxcut_header("[N] -> { [i] : 0 <= i < N }", "mc") == NULL);
	CHECK(maxcut_header("[N] -> { [i, j] : 0 <= i < N and j >= 0 }", "mc") ==
		  NULL);
	CHECK(maxcut_header(RECT2, NULL) == NULL);
	CHECK(maxcut_header(RECT2, "") == NULL);
	CHECK(maxcut_header(RECT2, "1mc") == NULL);
	CHECK(maxcut_header(RECT2, "m-c") == NULL);
	CHECK(maxcut_header(NULL, "mc") == NULL); /* no input domain */
	trahrhe_context_t *ctx = new_context();
	trahrhe_context_parse_input_domain(ctx, (char *)RECT2);
	CHECK(trahrhe_generate_maxcut_header(ctx, NULL, "mc") != 0);
	trahrhe_context_free(ctx);
	CHECK(trahrhe_generate_maxcut_header(NULL, stdout, "mc") != 0);
}

int main(void) {
	test_errors();
	test_maxcut();
	test_options_invalidate();
	test_exact_inversion_error();
	test_ehrhart_values();
	test_reset_domain(0);
	test_reset_domain(2);
	test_getters();
	test_print();
	test_expr_dichotomy();
	test_expr_exact(RECT2, "[N, M] -> { : N = 3 and M = 5 }");
	test_expr_exact(TRI3, "[N] -> { : N = 4 }");

	if (failures) {
		fprintf(stderr, "%d check(s) failed\n", failures);
		return EXIT_FAILURE;
	}
	printf("all API tests passed\n");
	return EXIT_SUCCESS;
}
