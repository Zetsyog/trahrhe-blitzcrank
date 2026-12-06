/**
 * @file
 * Tests of the C and isl text of the pieces of isl objects
 * (lib/trahrhe/codegen/), on hand-written isl objects.
 *
 * These cover cases that the domains of the golden and rank tests do not
 * produce, in particular conditions that contain ':' (exists), which the
 * code used to cut when it split the printed text.
 *
 * Not covered: a select nested inside an operand of a pw_aff expression.
 * isl's public API cannot build one, and trahrhe_emit_assign() prints such
 * an operand whole (valid C).
 */
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <isl/aff.h>
#include <isl/ctx.h>
#include <isl/polynomial.h>
#include <isl/set.h>

#include <trahrhe/codegen/codegen.h>
#include <trahrhe/codegen/internal.h>
#include <trahrhe/codegen/isl_c.h>

static int failures = 0;

#define CHECK(cond)                                                            \
	do {                                                                       \
		if (!(cond)) {                                                         \
			fprintf(stderr, "%s:%d: CHECK failed: %s\n", __FILE__, __LINE__,   \
					#cond);                                                    \
			failures++;                                                        \
		}                                                                      \
	} while (0)

/** @brief Compare and free `actual` */
#define CHECK_STR(actual, expected)                                            \
	check_str(__FILE__, __LINE__, #actual, (actual), (expected))

static void check_str(const char *file, int line, const char *what,
					  char *actual, const char *expected) {
	if (actual == NULL || strcmp(actual, expected) != 0) {
		fprintf(stderr,
				"%s:%d: %s\n"
				"  expected: \"%s\"\n"
				"  actual:   \"%s\"\n",
				file, line, what, expected, actual ? actual : "(null)");
		failures++;
	}
	free(actual);
}

static isl_ctx *ctx;

static isl_set *set(const char *str) { return isl_set_read_from_str(ctx, str); }

static isl_pw_qpolynomial *pwqp(const char *str) {
	return isl_pw_qpolynomial_read_from_str(ctx, str);
}

/** @brief Output of an emitter writing to a FILE */
typedef struct {
	FILE *f;
	char *buf;
	size_t len;
} output_t;

static FILE *output_open(output_t *out) {
	out->buf = NULL;
	out->len = 0;
	out->f = open_memstream(&out->buf, &out->len);
	return out->f;
}

static char *output_close(output_t *out) {
	fclose(out->f);
	return out->buf;
}

static void test_set_to_c(void) {
	isl_set *s = set("[N] -> { : }");
	CHECK_STR(trahrhe_set_to_c(s), "");
	isl_set_free(s);

	s = set("[N] -> { : 1 = 0 }");
	CHECK_STR(trahrhe_set_to_c(s), "0");
	isl_set_free(s);

	s = set("[N, M] -> { : N >= 1 and M >= N }");
	CHECK_STR(trahrhe_set_to_c(s), "-1 + N >= 0 && -N + M >= 0");
	isl_set_free(s);

	s = set("[N] -> { : N <= 0 or N >= 10 }");
	CHECK_STR(trahrhe_set_to_c(s), "(-N >= 0) || (-10 + N >= 0)");
	isl_set_free(s);
}

static void test_pw_qp_to_c_pieces(void) {
	trahrhe_c_pieces_t p;

	/* no piece: the value 0 everywhere */
	isl_pw_qpolynomial *q = pwqp("[N] -> { 0 }");
	CHECK(trahrhe_pw_qp_to_c_pieces(q, &p) == 0);
	CHECK(p.n == 1 && p.p[0].cond == NULL && strcmp(p.p[0].value, "0") == 0);
	trahrhe_c_pieces_clear(&p);
	isl_pw_qpolynomial_free(q);

	/* a single piece on the universe: no condition */
	q = pwqp("[N] -> { N * N }");
	CHECK(trahrhe_pw_qp_to_c_pieces(q, &p) == 0);
	CHECK(p.n == 1 && p.p[0].cond == NULL);
	CHECK_STR(p.n == 1 ? strdup(p.p[0].value) : NULL, "N*N");
	trahrhe_c_pieces_clear(&p);
	isl_pw_qpolynomial_free(q);

	q = pwqp("[N] -> { N : N >= 0; -N : N < 0 }");
	CHECK(trahrhe_pw_qp_to_c_pieces(q, &p) == 0);
	CHECK(p.n == 2);
	if (p.n == 2) {
		CHECK_STR(strdup(p.p[0].cond), "N >= 0");
		CHECK_STR(strdup(p.p[0].value), "N");
		CHECK_STR(strdup(p.p[1].cond), "-1 - N >= 0");
		CHECK_STR(strdup(p.p[1].value), "-N");
	}
	trahrhe_c_pieces_clear(&p);
	isl_pw_qpolynomial_free(q);

	/* a condition with an existential variable */
	q = pwqp("[N] -> { N : exists (e0, e1 : N = 3e0 + 5e1 and e0 >= 0 and "
			 "e1 >= 0) }");
	CHECK(trahrhe_pw_qp_to_c_pieces(q, &p) == 0);
	CHECK(p.n == 1 && p.p[0].cond != NULL);
	trahrhe_c_pieces_clear(&p);
	isl_pw_qpolynomial_free(q);
}

static void test_pw_fold_to_c_pieces(void) {
	trahrhe_c_pieces_t p;
	isl_pw_qpolynomial_fold *fold = isl_pw_qpolynomial_fold_read_from_str(
		ctx, "[N] -> { max(N, 2N) : N >= 0 }");
	CHECK(trahrhe_pw_fold_to_c_pieces(fold, &p) == 0);
	CHECK(p.n == 1 && p.p[0].cond != NULL);
	if (p.n == 1 && p.p[0].cond != NULL) {
		CHECK_STR(strdup(p.p[0].cond), "N >= 0");
	}
	trahrhe_c_pieces_clear(&p);
	isl_pw_qpolynomial_fold_free(fold);
}

/**
 * @brief The old code split the printed polynomial on ':', which cut a
 * condition "exists (e0: ...)" after "e0".
 */
static void test_isl_pieces_exists(void) {
	trahrhe_c_pieces_t p;
	isl_pw_qpolynomial *q =
		pwqp("[N] -> { N : exists (e0, e1 : N = 3e0 + 5e1 and e0 >= 0 and "
			 "e1 >= 0); -N : N < 0 }");
	CHECK(trahrhe_pw_qp_to_isl_pieces(q, &p) == 0);
	CHECK(p.n == 2);
	if (p.n == 2) {
		CHECK_STR(strdup(p.p[0].value), "N");
		CHECK_STR(strdup(p.p[0].cond), "exists (e0: 3e0 >= N and 5e0 <= 2N)");
		CHECK_STR(strdup(p.p[1].value), "-N");
		CHECK_STR(strdup(p.p[1].cond), "N < 0");
	}
	trahrhe_c_pieces_clear(&p);
	isl_pw_qpolynomial_free(q);

	/* the domain tuple belongs to the value */
	q = pwqp("[N] -> { [i] -> i : exists (e0, e1 : i = 3e0 + 5e1 and "
			 "0 <= e0 <= N and 0 <= e1) }");
	CHECK(trahrhe_pw_qp_to_isl_pieces(q, &p) == 0);
	CHECK(p.n == 1);
	if (p.n == 1) {
		CHECK_STR(strdup(p.p[0].value), "[i] -> i");
		CHECK_STR(strdup(p.p[0].cond),
				  "exists (e0: 3e0 >= i and -N + 2i <= 5e0 <= 2i)");
	}
	trahrhe_c_pieces_clear(&p);
	isl_pw_qpolynomial_free(q);

	/* whole domain, and no piece at all */
	q = pwqp("[N] -> { N * N }");
	CHECK(trahrhe_pw_qp_to_isl_pieces(q, &p) == 0);
	CHECK(p.n == 1 && p.p[0].cond == NULL);
	trahrhe_c_pieces_clear(&p);
	isl_pw_qpolynomial_free(q);
	q = pwqp("[N] -> { 0 }");
	CHECK(trahrhe_pw_qp_to_isl_pieces(q, &p) == 0);
	CHECK(p.n == 1 && p.p[0].cond == NULL);
	if (p.n == 1) {
		CHECK_STR(strdup(p.p[0].value), "0");
	}
	trahrhe_c_pieces_clear(&p);
	isl_pw_qpolynomial_free(q);
}

/**
 * @brief -p output of a polynomial whose condition has an existential variable
 */
static void test_print_polynomial_exists(void) {
	isl_pw_qpolynomial *q =
		pwqp("[N] -> { N : exists (e0, e1 : N = 3e0 + 5e1 and e0 >= 0 and "
			 "e1 >= 0); -N : N < 0 }");
	output_t out;
	CHECK(trahrhe_codegen_print_polynomial(output_open(&out), q, false) == 0);
	CHECK_STR(output_close(&out), "==== Ehrhart Polynomials ====\n"
								  "-----------------------------\n"
								  "Case no. 0\n"
								  "----------\n"
								  "Validity domain :\n"
								  "    exists (e0: 3e0 >= N and 5e0 <= 2N)\n"
								  "Ehrhart Expression :\n"
								  "    N\n"
								  "\n"
								  "Case no. 1\n"
								  "----------\n"
								  "Validity domain :\n"
								  "    N < 0\n"
								  "Ehrhart Expression :\n"
								  "    -N\n"
								  "\n");
	isl_pw_qpolynomial_free(q);

	q = pwqp("[N] -> { N * N }");
	CHECK(trahrhe_codegen_print_polynomial(output_open(&out), q, true) == 0);
	CHECK_STR(output_close(&out), "==== Ranking Polynomials ====\n"
								  "-----------------------------\n"
								  "Case no. 0\n"
								  "----------\n"
								  "Validity domain :\n"
								  "    Whole domain\n"
								  "Ranking Expression :\n"
								  "    N^2\n"
								  "\n");
	isl_pw_qpolynomial_free(q);
}

/**
 * @brief guards and rank bounds of the closed forms must be valid C, also on
 * the universe
 */
static void test_closed_form_text(void) {
	isl_set *s = set("[N] -> { : }");
	CHECK_STR(trahrhe_set_to_c_cond(s), "1");
	isl_set_free(s);

	isl_pw_qpolynomial *q = pwqp("[N] -> { N * N }");
	CHECK_STR(trahrhe_rank_bound_to_c(q), "N*N");
	isl_pw_qpolynomial_free(q);

	/* the first piece only (TODO.md, 1.) */
	q = pwqp("[N] -> { N : N >= 0; -N : N < 0 }");
	CHECK_STR(trahrhe_rank_bound_to_c(q), "N");
	isl_pw_qpolynomial_free(q);
}

static char *assign(unsigned depth, const char *pa_str) {
	isl_pw_aff *pa = isl_pw_aff_read_from_str(ctx, pa_str);
	output_t out;
	int rc = trahrhe_emit_assign(output_open(&out), depth, "x", pa);
	char *text = output_close(&out);
	isl_pw_aff_free(pa);
	if (rc != 0) {
		free(text);
		return NULL;
	}
	return text;
}

static void test_emit_assign(void) {
	CHECK_STR(assign(1, "[N] -> { [(N + 1)] }"), "\tx = N + 1;\n");
	CHECK_STR(assign(2, "[N] -> { [(N + 1)] }"), "\t\tx = N + 1;\n");
	CHECK_STR(assign(1, "[N] -> { [(N)] : N >= 0; [(0)] : N < 0 }"),
			  "\tif (N <= -1) {\n"
			  "\t\tx = 0;\n"
			  "\t} else {\n"
			  "\t\tx = N;\n"
			  "\t}\n");
	const char *three =
		"[N] -> { [(N)] : N >= 10; [(2N)] : 0 <= N < 10; [(0)] : N < 0 }";
	CHECK_STR(assign(1, three), "\tif (N <= -1) {\n"
								"\t\tx = 0;\n"
								"\t} else if (N >= 10) {\n"
								"\t\tx = N;\n"
								"\t} else {\n"
								"\t\tx = 2 * N;\n"
								"\t}\n");
	CHECK_STR(assign(2, three), "\t\tif (N <= -1) {\n"
								"\t\t\tx = 0;\n"
								"\t\t} else if (N >= 10) {\n"
								"\t\t\tx = N;\n"
								"\t\t} else {\n"
								"\t\t\tx = 2 * N;\n"
								"\t\t}\n");
}

/** @brief a polynomial function with two pieces and its failure path */
static void test_emit_polynomial(void) {
	isl_set *s = set("[N] -> { [i, j] : 0 <= i < N and 0 <= j <= i }");
	isl_pw_qpolynomial *q =
		pwqp("[N] -> { [i, j] -> (i + j) : i >= 1; [i, j] -> 1 : i = 0 }");
	output_t out;
	CHECK(trahrhe_emit_polynomial(output_open(&out), TRAHRHE_POLY_RANKING,
								  false, q, s) == 0);
	CHECK_STR(output_close(&out),
			  "/******************************** Ranking Polynomials "
			  "********************************/\n"
			  "static inline long int Ranking(long int i, long int j, long "
			  "int N)\n"
			  "{\n"
			  "\tif (-1 + i >= 0)\n"
			  "\t\treturn (i + j);\n"
			  "\tif (i == 0)\n"
			  "\t\treturn 1;\n"
			  "\tfprintf(stderr, \"Error Ranking: no corresponding domain: "
			  "(i, j, N) = (%ld, %ld, %ld)\\n\", i, j, N);\n"
			  "\texit(1);\n"
			  "}\n"
			  "\n");
	isl_pw_qpolynomial_free(q);

	/* Ehrhart: the parameters only */
	q = pwqp("[N] -> { N : N >= 1 }");
	CHECK(trahrhe_emit_polynomial(output_open(&out), TRAHRHE_POLY_EHRHART,
								  false, q, s) == 0);
	CHECK_STR(output_close(&out),
			  "/******************************** Ehrhart Polynomials "
			  "********************************/\n"
			  "static inline long int Ehrhart(long int N)\n"
			  "{\n"
			  "\tif (-1 + N >= 0)\n"
			  "\t\treturn N;\n"
			  "\tfprintf(stderr, \"Error Ehrhart: no corresponding domain: "
			  "(N) = (%ld)\\n\", N);\n"
			  "\texit(1);\n"
			  "}\n"
			  "\n");
	isl_pw_qpolynomial_free(q);
	isl_set_free(s);
}

int main(void) {
	ctx = isl_ctx_alloc();
	test_set_to_c();
	test_pw_qp_to_c_pieces();
	test_pw_fold_to_c_pieces();
	test_isl_pieces_exists();
	test_print_polynomial_exists();
	test_closed_form_text();
	test_emit_assign();
	test_emit_polynomial();
	isl_ctx_free(ctx);
	if (failures != 0) {
		fprintf(stderr, "%d failure(s)\n", failures);
		return 1;
	}
	return 0;
}
