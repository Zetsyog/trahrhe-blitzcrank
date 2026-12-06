#ifndef TRAHRHE_CODEGEN_H
#define TRAHRHE_CODEGEN_H

/* Entry points of lib/trahrhe/codegen/, used by lib/trahrhe.c */

#include <stdbool.h>
#include <stdio.h>

#include <isl/polynomial.h>
#include <isl/set.h>

#include <trahrhe/expr.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Header of a domain without tiling: Ehrhart, Ranking and trahrhe_<x> for
 * every variable. Returns 0 or -1. */
int trahrhe_codegen_header(__isl_keep isl_set *set,
						   __isl_keep isl_pw_qpolynomial *ehrhart,
						   __isl_keep isl_pw_qpolynomial *ranking,
						   const trahrhe_expr_list_t *exprs, FILE *f);

/*
 * Header of a tiled domain: the functions of the first level (domain `set`)
 * when gen_header_level <= 0, then those of the tiling levels
 * 1 .. tiling_level - 1 (domains tiling_set[level - 1]), all of them when
 * gen_header_level == -1, only level gen_header_level otherwise.
 * Returns 0 or -1.
 */
int trahrhe_codegen_tiling_header(
	__isl_keep isl_set *set, __isl_keep isl_pw_qpolynomial *ehrhart,
	__isl_keep isl_pw_qpolynomial *ranking, isl_set **tiling_set,
	isl_pw_qpolynomial **tiling_ehrhart, isl_pw_qpolynomial **tiling_ranking,
	int tiling_level, const trahrhe_expr_list_t *exprs, FILE *f,
	int gen_header_level);

/* Every piece of an Ehrhart or ranking polynomial, in isl format.
 * Returns 0 or -1. */
int trahrhe_codegen_print_polynomial(FILE *fd,
									 __isl_keep isl_pw_qpolynomial *pwqp,
									 bool ranking);

/* Maxcut header of `set` (see maxcut.c): <name>_count(params, s, t, c) and
 * <name>(params, b, t). Returns 0 or -1. */
int trahrhe_codegen_maxcut(__isl_keep isl_set *set, const char *name, FILE *f);

/* Every piece of the trahrhe expressions of the first nb_var variables */
void trahrhe_codegen_print_expressions(FILE *fd,
									   const trahrhe_expr_list_t *exprs,
									   __isl_keep isl_set *set, int nb_var);

#ifdef __cplusplus
} // extern "C"
#endif

#endif // TRAHRHE_CODEGEN_H
