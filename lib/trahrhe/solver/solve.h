#ifndef TRAHRHE_SOLVER_SOLVE_H
#define TRAHRHE_SOLVER_SOLVE_H

#include <stdbool.h>
#include <stddef.h>

#include <isl/polynomial.h>
#include <isl/set.h>

#include <trahrhe/expr.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Invert the ranking polynomial in its dimension `dimension`: for each piece
 * of ranking, the closed form of that dimension as a function of the rank pc
 * (see trahrhe_expr_piece_t).
 *
 * The pieces of ranking have every dimension of domain as a parameter, after
 * the parameters of domain. With tiling, domain is the tiling set of the
 * level, whose first dimension is inverted (dimension 0).
 *
 * Returns nullptr when no piece has a closed form (the dichotomic search is
 * then used) or on error, in which case *error is set.
 */
trahrhe_expr_t *trahrhe_solve_ranking(__isl_take isl_set *domain,
									  __isl_keep isl_pw_qpolynomial *ranking,
									  int dimension, size_t tile_level,
									  bool *error);

#ifdef __cplusplus
}
#endif

#endif // TRAHRHE_SOLVER_SOLVE_H
