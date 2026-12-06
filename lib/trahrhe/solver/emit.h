#ifndef TRAHRHE_SOLVER_EMIT_H
#define TRAHRHE_SOLVER_EMIT_H

#include <stdio.h>

#include <trahrhe/expr.h>

#ifdef __cplusplus
extern "C" {
#endif

/** @brief Text of lib/trahrhe/solver/real_roots.h, embedded at build time */
extern const char trahrhe_real_roots_text[];

/**
 * @brief Emit the definitions the closed forms need (trahrhe_real_roots()),
 * once per generated header.
 * @param f Stream the definitions are written to.
 */
void trahrhe_emit_closed_form_support(FILE *f);

/**
 * @brief Emit the body of one piece of trahrhe_<x>_closed_form():
 *
 *   if (rank_min <= pc <= rank_max and domain) {
 *       for each real root x of the piece polynomial (= pc):
 *           main_var = floor(x); if (check) return main_var;
 *   }
 *
 * or, for a piece of constant value, main_var = value. rank_min, rank_max,
 * domain and check are C expressions.
 *
 * @param f Stream the code is written to.
 * @param piece The piece.
 * @param main_var Name of the main variable.
 * @param rank_min C expression of the lower rank bound.
 * @param rank_max C expression of the upper rank bound.
 * @param domain C condition on the parameters (and outer variables).
 * @param check C condition the value of main_var must satisfy.
 */
void trahrhe_emit_closed_form_piece(FILE *f, const trahrhe_expr_piece_t *piece,
									const char *main_var, const char *rank_min,
									const char *rank_max, const char *domain,
									const char *check);

/**
 * @brief Human readable form of the value of a piece, for `-p`: the constant
 * value, or "x such that <polynomial in x> = pc".
 * @param piece The piece.
 * @param main_var Name of the main variable.
 * @return A malloc'd string.
 */
char *trahrhe_piece_value_str(const trahrhe_expr_piece_t *piece,
							  const char *main_var);

#ifdef __cplusplus
}
#endif

#endif /* TRAHRHE_SOLVER_EMIT_H */
