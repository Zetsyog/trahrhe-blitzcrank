/**
 * @file
 * Tests of the domain transformations (lib/trahrhe/domain/), on hand-written
 * isl sets.
 *
 * Each result is compared to a set written independently from the definition
 * in domain.h (isl_set_is_equal), and its param and var names are checked in
 * order: the order of the params and vars decides how the polynomials are
 * printed in the generated code.
 */
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <isl/ctx.h>
#include <isl/set.h>

#include <trahrhe/domain/domain.h>

static int failures = 0;

#define CHECK(cond)                                                            \
	do {                                                                       \
		if (!(cond)) {                                                         \
			fprintf(stderr, "%s:%d: CHECK failed: %s\n", __FILE__, __LINE__,   \
					#cond);                                                    \
			failures++;                                                        \
		}                                                                      \
	} while (0)

static isl_ctx *ctx;

static isl_set *set(const char *str) { return isl_set_read_from_str(ctx, str); }

/**
 * @brief "a,b,c": the names of the dims of `type`, in order
 * @param s The set.
 * @param type Type of the dims.
 * @param buf Filled with the names.
 * @param size Size of buf.
 */
static void dim_names(isl_set *s, enum isl_dim_type type, char *buf,
					  size_t size) {
	buf[0] = '\0';
	isl_size n = isl_set_dim(s, type);
	for (isl_size i = 0; i < n; i++) {
		const char *name = isl_set_get_dim_name(s, type, i);
		strncat(buf, i ? "," : "", size - strlen(buf) - 1);
		strncat(buf, name ? name : "?", size - strlen(buf) - 1);
	}
}

/**
 * @brief Check and free `actual`: equal to `expected`, with these param and var
 * names
 */
#define CHECK_SET(actual, expected, params, vars)                              \
	check_set(__LINE__, (actual), (expected), (params), (vars))

static void check_set(int line, isl_set *actual, const char *expected,
					  const char *params, const char *vars) {
	if (actual == NULL) {
		fprintf(stderr, "%s:%d: NULL set\n", __FILE__, line);
		failures++;
		return;
	}
	isl_set *want = set(expected);
	if (isl_set_is_equal(actual, want) != isl_bool_true) {
		char *a = isl_set_to_str(actual);
		fprintf(stderr, "%s:%d: wrong set\n  expected: %s\n  actual:   %s\n",
				__FILE__, line, expected, a);
		free(a);
		failures++;
	}
	char names[512];
	dim_names(actual, isl_dim_param, names, sizeof(names));
	if (strcmp(names, params) != 0) {
		fprintf(stderr, "%s:%d: params \"%s\", expected \"%s\"\n", __FILE__,
				line, names, params);
		failures++;
	}
	dim_names(actual, isl_dim_set, names, sizeof(names));
	if (strcmp(names, vars) != 0) {
		fprintf(stderr, "%s:%d: vars \"%s\", expected \"%s\"\n", __FILE__, line,
				names, vars);
		failures++;
	}
	isl_set_free(want);
	isl_set_free(actual);
}

/* The expected sets name the counted point a, b, c: isl cannot parse a var
 * with the name of a param. isl_set_is_equal ignores the var names. */

static void test_ranking(void) {
	CHECK_SET(trahrhe_ranking_domain(set("[N] -> { [i] : 0 <= i < N }")),
			  "[N, i] -> { [a] : 0 <= a < N and 0 <= i < N and a <= i }", "N,i",
			  "i");

	CHECK_SET(trahrhe_ranking_domain(
				  set("[N] -> { [i, j, k] : 0 <= i < N and 0 <= j <= i and "
					  "0 <= k <= j }")),
			  "[N, i, j, k] -> { [a, b, c] : 0 <= a < N and 0 <= b <= a and "
			  "0 <= c <= b and 0 <= i < N and 0 <= j <= i and 0 <= k <= j and "
			  "(a < i or (a = i and b < j) or (a = i and b = j and c <= k)) }",
			  "N,i,j,k", "i,j,k");

	/* no params */
	CHECK_SET(
		trahrhe_ranking_domain(set("{ [i, j] : 0 <= i < 4 and 0 <= j <= i }")),
		"[i, j] -> { [a, b] : 0 <= a < 4 and 0 <= b <= a and 0 <= i < 4 and "
		"0 <= j <= i and (a < i or (a = i and b <= j)) }",
		"i,j", "i,j");

	/* not convex */
	CHECK_SET(trahrhe_ranking_domain(
				  set("[N] -> { [i, j] : 0 <= i < N and 0 <= j < N and "
					  "(j <= 2 or j >= N - 3) }")),
			  "[N, i, j] -> { [a, b] : 0 <= a < N and 0 <= b < N and "
			  "(b <= 2 or b >= N - 3) and 0 <= i < N and 0 <= j < N and "
			  "(j <= 2 or j >= N - 3) and (a < i or (a = i and b <= j)) }",
			  "N,i,j", "i,j");

	/* existential variables (floord) */
	CHECK_SET(trahrhe_ranking_domain(
				  set("{ [x, y] : 0 <= x <= 5 and floord(x + 1, 2) <= y <= "
					  "floord(x + 6, 2) }")),
			  "[x, y] -> { [a, b] : 0 <= a <= 5 and floord(a + 1, 2) <= b <= "
			  "floord(a + 6, 2) and 0 <= x <= 5 and floord(x + 1, 2) <= y <= "
			  "floord(x + 6, 2) and (a < x or (a = x and b <= y)) }",
			  "x,y", "x,y");

	isl_set *s = set("[N] -> { : N > 0 }");
	CHECK(trahrhe_ranking_domain(s) == NULL);
}

static const char *TRI3 =
	"[N] -> { [i, j, k] : 0 <= i < N and 0 <= j <= i and 0 <= k <= j }";

static void test_tiling(void) {
	CHECK_SET(trahrhe_tiling_domain(set(TRI3), 1),
			  "[N, lbi, ubi] -> { [j, i, k] : 0 <= i < N and 0 <= j <= i and "
			  "0 <= k <= j and lbi <= i <= ubi and "
			  "0 <= lbi <= ubi <= N - 1 }",
			  "N,lbi,ubi", "j,i,k");

	CHECK_SET(trahrhe_tiling_domain(set(TRI3), 2),
			  "[N, lbi, ubi, lbj, ubj] -> { [k, i, j] : 0 <= i < N and "
			  "0 <= j <= i and 0 <= k <= j and lbi <= i <= ubi and "
			  "0 <= lbi <= ubi <= N - 1 and lbj <= j <= ubj and "
			  "0 <= lbj <= ubj <= N - 1 }",
			  "N,lbi,ubi,lbj,ubj", "k,i,j");

	/* the max of i and j has two pieces: min(M - 1, N - 2) */
	const char *nm3 = "[N, M] -> { [i, j, k] : N >= 11 and M >= 101 and "
					  "0 <= i < N and i <= j < M and j < k < N }";
	CHECK_SET(trahrhe_tiling_domain(set(nm3), 1),
			  "[N, M, lbi, ubi] -> { [j, i, k] : N >= 11 and M >= 101 and "
			  "0 <= i < N and i <= j < M and j < k < N and "
			  "lbi <= i <= ubi and 0 <= lbi <= ubi and ubi <= M - 1 and "
			  "ubi <= N - 2 }",
			  "N,M,lbi,ubi", "j,i,k");
	CHECK_SET(trahrhe_tiling_domain(set(nm3), 2),
			  "[N, M, lbi, ubi, lbj, ubj] -> { [k, i, j] : N >= 11 and "
			  "M >= 101 and 0 <= i < N and i <= j < M and j < k < N and "
			  "lbi <= i <= ubi and 0 <= lbi <= ubi and ubi <= M - 1 and "
			  "ubi <= N - 2 and lbj <= j <= ubj and 0 <= lbj <= ubj and "
			  "ubj <= M - 1 and ubj <= N - 2 }",
			  "N,M,lbi,ubi,lbj,ubj", "k,i,j");

	/* no params, existential variables (floord) */
	const char *skew3 = "{ [x, y, z] : 0 <= x <= 19 and floord(x + 1, 2) <= "
						"y <= floord(x + 50, 2) and floord(x + 1, 2) <= z <= "
						"floord(x + 38, 2) }";
	CHECK_SET(trahrhe_tiling_domain(set(skew3), 1),
			  "[lbx, ubx] -> { [y, x, z] : 0 <= x <= 19 and floord(x + 1, 2) "
			  "<= y <= floord(x + 50, 2) and floord(x + 1, 2) <= z <= "
			  "floord(x + 38, 2) and lbx <= x <= ubx and "
			  "0 <= lbx <= ubx <= 19 }",
			  "lbx,ubx", "y,x,z");
	CHECK_SET(trahrhe_tiling_domain(set(skew3), 2),
			  "[lbx, ubx, lby, uby] -> { [z, x, y] : 0 <= x <= 19 and "
			  "floord(x + 1, 2) <= y <= floord(x + 50, 2) and "
			  "floord(x + 1, 2) <= z <= floord(x + 38, 2) and "
			  "lbx <= x <= ubx and 0 <= lbx <= ubx <= 19 and "
			  "lby <= y <= uby and 0 <= lby <= uby <= 34 }",
			  "lbx,ubx,lby,uby", "z,x,y");

	/* not convex (the legacy code appended the bounds to the printed set,
	 * so they only applied to its last disjunct). For N <= 5, i >= 5 is
	 * impossible: the max of j is 2. */
	const char *holes = "[N] -> { [i, j, k] : 0 <= i < N and 0 <= j < N and "
						"0 <= k < N and (j <= 2 or i >= 5) }";
	CHECK_SET(trahrhe_tiling_domain(set(holes), 2),
			  "[N, lbi, ubi, lbj, ubj] -> { [k, i, j] : 0 <= i < N and "
			  "0 <= j < N and 0 <= k < N and (j <= 2 or i >= 5) and "
			  "lbi <= i <= ubi and 0 <= lbi <= ubi <= N - 1 and "
			  "lbj <= j <= ubj and 0 <= lbj <= ubj <= N - 1 and "
			  "(N >= 6 or ubj <= 2) }",
			  "N,lbi,ubi,lbj,ubj", "k,i,j");

	/* not convex, with tiling level 1 */
	CHECK_SET(trahrhe_tiling_domain(
				  set("[N] -> { [i, j] : 0 <= i < N and 0 <= j < N and "
					  "(j <= 2 or j >= N - 3) }"),
				  1),
			  "[N, lbi, ubi] -> { [j, i] : 0 <= i < N and 0 <= j < N and "
			  "(j <= 2 or j >= N - 3) and lbi <= i <= ubi and "
			  "0 <= lbi <= ubi <= N - 1 }",
			  "N,lbi,ubi", "j,i");

	/* out of range */
	CHECK(trahrhe_tiling_domain(set(TRI3), 0) == NULL);
	CHECK(trahrhe_tiling_domain(set(TRI3), 3) == NULL);
}

int main(void) {
	ctx = isl_ctx_alloc();
	test_ranking();
	test_tiling();
	isl_ctx_free(ctx);
	if (failures) {
		fprintf(stderr, "%d failure(s)\n", failures);
		return EXIT_FAILURE;
	}
	printf("all domain tests passed\n");
	return EXIT_SUCCESS;
}
