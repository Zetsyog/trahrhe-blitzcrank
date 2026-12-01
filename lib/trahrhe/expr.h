#ifndef TRAHRHE_EXPR_H
#define TRAHRHE_EXPR_H

#include <stddef.h>

#include <isl/polynomial.h>
#include <isl/set.h>

#include <trahrhe/trahrhe.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Closed form of one inverted ranking function (one per dimension, or per
 * tiling level). Each piece reads:
 *
 *   if (rank_min <= pc <= rank_max and domain) {
 *       main_var = value;
 *       if (check) return main_var;
 *   }
 *
 * The isl objects belong to the isl_ctx of the trahrhe context that computed
 * them.
 */
struct trahrhe_expr_piece {
	/* ranking polynomial restricted to the lexmin of the ranking piece */
	isl_pw_qpolynomial *rank_min;
	/* ranking polynomial restricted to the lexmax of the ranking piece */
	isl_pw_qpolynomial *rank_max;
	/* constraints on the parameters (and outer variables) */
	isl_set *domain;
	/* same constraints, including the main variable */
	isl_set *check;
	/* maxima expression (or constant) of the main variable */
	char *value;
};

struct trahrhe_expr {
	size_t n;
	size_t cap;
	struct trahrhe_expr_piece *pieces;
};

struct trahrhe_expr_list {
	size_t n;
	/* NULL entries: no closed form, the dichotomic search is used */
	struct trahrhe_expr **exprs;
};

/* Allocate an empty expression (exits on out of memory) */
trahrhe_expr_t *trahrhe_expr_alloc(void);

void trahrhe_expr_free(trahrhe_expr_t *expr);

/*
 * Append a piece. Takes the isl objects and copies value.
 * Returns 0, or -1 if an argument is NULL (everything given is freed).
 */
int trahrhe_expr_add_piece(trahrhe_expr_t *expr,
						   __isl_take isl_pw_qpolynomial *rank_min,
						   __isl_take isl_pw_qpolynomial *rank_max,
						   __isl_take isl_set *domain,
						   __isl_take isl_set *check, const char *value);

/* Allocate a list of n NULL expressions (exits on out of memory) */
trahrhe_expr_list_t *trahrhe_expr_list_alloc(size_t n);

/*
 * C text of a rank bound: the expression of the first piece of pwqp printed
 * in C format, i.e. between its first '?' and the next ':'.
 * Returns a malloc'd string, or NULL.
 */
char *trahrhe_rank_bound_to_c(__isl_keep isl_pw_qpolynomial *pwqp);

/*
 * C condition equivalent to set: the guard of isl_set_card(set) printed in C
 * format, i.e. the text before its first '?'.
 * Returns a malloc'd string, or NULL.
 */
char *trahrhe_set_to_c_cond(__isl_keep isl_set *set);

#ifdef __cplusplus
}
#endif

#endif // TRAHRHE_EXPR_H
