#ifndef TRAHRHE_SOLVER_EMIT_H
#define TRAHRHE_SOLVER_EMIT_H

#include <stdio.h>

#include <trahrhe/expr.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Text of lib/trahrhe/solver/real_roots.h, embedded at build time */
extern const char trahrhe_real_roots_text[];

/*
 * Emit the definitions the closed forms need (trahrhe_real_roots()), once
 * per generated header.
 */
void trahrhe_emit_closed_form_support(FILE *f);

/*
 * Emit the body of one piece of trahrhe_<x>_closed_form():
 *
 *   if (rank_min <= pc <= rank_max and domain) {
 *       for each real root x of the piece polynomial (= pc):
 *           main_var = floor(x); if (check) return main_var;
 *   }
 *
 * or, for a piece of constant value, main_var = value. rank_min, rank_max,
 * domain and check are C expressions.
 */
void trahrhe_emit_closed_form_piece(FILE *f, const trahrhe_expr_piece_t *piece,
									const char *main_var, const char *rank_min,
									const char *rank_max, const char *domain,
									const char *check);

/*
 * Human readable form of the value of a piece, for `-p`: the constant value,
 * or "x such that <polynomial in x> = pc". Returns a malloc'd string.
 */
char *trahrhe_piece_value_str(const trahrhe_expr_piece_t *piece,
							  const char *main_var);

#ifdef __cplusplus
}
#endif

#endif // TRAHRHE_SOLVER_EMIT_H
