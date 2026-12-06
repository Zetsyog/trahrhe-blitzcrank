#ifndef TRAHRHE_EXPR_H
#define TRAHRHE_EXPR_H

#include <stdbool.h>
#include <stddef.h>

#include <isl/polynomial.h>
#include <isl/set.h>

#include <trahrhe/trahrhe.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Closed form of one inverted ranking function (one per dimension, or
 * per tiling level). Each piece reads:
 *
 *   if (rank_min <= pc <= rank_max and domain) {
 *       for main_var in (value) or (floor of the real roots x of
 *               coeffs[0] + coeffs[1] x + ... + coeffs[degree] x^degree = pc):
 *           if (check) return main_var;
 *   }
 *
 * The isl objects belong to the isl_ctx of the trahrhe context that computed
 * them.
 */
struct trahrhe_expr_piece {
	/**
	 * @brief ranking polynomial restricted to the lexmin of the ranking piece
	 */
	isl_pw_qpolynomial *rank_min;
	/**
	 * @brief ranking polynomial restricted to the lexmax of the ranking piece
	 */
	isl_pw_qpolynomial *rank_max;
	/** @brief constraints on the parameters (and outer variables) */
	isl_set *domain;
	/** @brief same constraints, including the main variable */
	isl_set *check;
	/**
	 * @brief C expression of the main variable when it is constant on the
	 * piece, NULL otherwise
	 */
	char *value;
	/**
	 * @brief otherwise: the ranking polynomial in the main variable
	 * (degree >= 1), coefficients as C expressions of type long double, lowest
	 * first
	 */
	int degree;
	char **coeffs;
};

struct trahrhe_expr {
	size_t n;
	size_t cap;
	struct trahrhe_expr_piece *pieces;
};

struct trahrhe_expr_list {
	size_t n;
	/** @brief NULL entries: no closed form, the dichotomic search is used */
	struct trahrhe_expr **exprs;
};

/**
 * @brief Allocate an empty expression (exits on out of memory)
 * @return The expression, to be freed with trahrhe_expr_free().
 */
trahrhe_expr_t *trahrhe_expr_alloc(void);

void trahrhe_expr_free(trahrhe_expr_t *expr);

/**
 * @brief Append a piece of constant value. Takes the isl objects and copies
 * value.
 * @param expr The expression.
 * @param rank_min Ranking polynomial at the lexmin of the piece, taken.
 * @param rank_max Ranking polynomial at the lexmax of the piece, taken.
 * @param domain Constraints on the parameters (and outer variables), taken.
 * @param check The same, including the main variable, taken.
 * @param value C expression of the main variable, copied.
 * @return 0, or -1 if an argument is NULL (everything given is freed).
 */
int trahrhe_expr_add_piece(trahrhe_expr_t *expr,
						   __isl_take isl_pw_qpolynomial *rank_min,
						   __isl_take isl_pw_qpolynomial *rank_max,
						   __isl_take isl_set *domain,
						   __isl_take isl_set *check, const char *value);

/**
 * @brief Append a piece where the main variable is a root of the polynomial
 * coeffs[0..degree] (degree >= 1) equal to pc. Takes the isl objects and
 * copies the coefficients.
 * @param expr The expression.
 * @param rank_min Ranking polynomial at the lexmin of the piece, taken.
 * @param rank_max Ranking polynomial at the lexmax of the piece, taken.
 * @param domain Constraints on the parameters (and outer variables), taken.
 * @param check The same, including the main variable, taken.
 * @param degree Degree of the polynomial (>= 1).
 * @param coeffs degree + 1 coefficients, lowest first, as C expressions of
 * type long double, copied.
 * @return 0, or -1 if an argument is NULL (everything given is freed).
 */
int trahrhe_expr_add_polynomial_piece(trahrhe_expr_t *expr,
									  __isl_take isl_pw_qpolynomial *rank_min,
									  __isl_take isl_pw_qpolynomial *rank_max,
									  __isl_take isl_set *domain,
									  __isl_take isl_set *check, int degree,
									  char *const *coeffs);

/**
 * @brief Allocate a list of n NULL expressions (exits on out of memory)
 * @param n Number of entries.
 * @return The list, to be freed with trahrhe_expr_list_free().
 */
trahrhe_expr_list_t *trahrhe_expr_list_alloc(size_t n);

/**
 * @brief true if one of the expressions of the list has a closed form
 * @param list The list.
 * @return Whether an entry is not NULL.
 */
bool trahrhe_expr_list_has_expr(const trahrhe_expr_list_t *list);

#ifdef __cplusplus
}
#endif

#endif /* TRAHRHE_EXPR_H */
