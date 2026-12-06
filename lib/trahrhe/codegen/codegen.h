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

/**
 * @brief Header of a domain without tiling: Ehrhart, Ranking and trahrhe_<x>
 * for every variable.
 * @param set The domain.
 * @param ehrhart Ehrhart polynomial of the domain.
 * @param ranking Ranking polynomial of the domain.
 * @param exprs Closed forms of the inverted ranking polynomial, one entry
 * per variable (NULL entries: dichotomic search).
 * @param f Stream the header is written to.
 * @return 0 on success, -1 on error.
 */
int trahrhe_codegen_header(__isl_keep isl_set *set,
						   __isl_keep isl_pw_qpolynomial *ehrhart,
						   __isl_keep isl_pw_qpolynomial *ranking,
						   const trahrhe_expr_list_t *exprs, FILE *f);

/**
 * @brief Header of a tiled domain: the functions of the first level (domain
 * `set`) when gen_header_level <= 0, then those of the tiling levels 1 ..
 * tiling_level - 1 (domains tiling_set[level - 1]), all of them when
 * gen_header_level == -1, only level gen_header_level otherwise.
 * @param set The domain.
 * @param ehrhart Ehrhart polynomial of the domain.
 * @param ranking Ranking polynomial of the domain.
 * @param tiling_set Domains of the tiling levels 1 .. tiling_level - 1.
 * @param tiling_ehrhart Ehrhart polynomials of these tiling levels.
 * @param tiling_ranking Ranking polynomials of these tiling levels.
 * @param tiling_level Number of tiling levels, the first one included.
 * @param exprs Closed forms of the inverted ranking polynomials, one entry
 * per level (NULL entries: dichotomic search).
 * @param f Stream the header is written to.
 * @param gen_header_level Level to generate, -1 for all of them.
 * @return 0 on success, -1 on error.
 */
int trahrhe_codegen_tiling_header(
	__isl_keep isl_set *set, __isl_keep isl_pw_qpolynomial *ehrhart,
	__isl_keep isl_pw_qpolynomial *ranking, isl_set **tiling_set,
	isl_pw_qpolynomial **tiling_ehrhart, isl_pw_qpolynomial **tiling_ranking,
	int tiling_level, const trahrhe_expr_list_t *exprs, FILE *f,
	int gen_header_level);

/**
 * @brief Every piece of an Ehrhart or ranking polynomial, in isl format.
 * @param fd Stream the pieces are printed to.
 * @param pwqp The polynomial.
 * @param ranking true for a ranking polynomial, false for an Ehrhart one.
 * @return 0 on success, -1 on error.
 */
int trahrhe_codegen_print_polynomial(FILE *fd,
									 __isl_keep isl_pw_qpolynomial *pwqp,
									 bool ranking);

/**
 * @brief Maxcut header of `set` (see maxcut.c): <name>_count(params, s, t, c)
 * and <name>(params, b, t).
 * @param set The domain, with at least two dimensions.
 * @param name Prefix of the generated functions.
 * @param f Stream the header is written to.
 * @return 0 on success, -1 on error.
 */
int trahrhe_codegen_maxcut(__isl_keep isl_set *set, const char *name, FILE *f);

/**
 * @brief Every piece of the trahrhe expressions of the first nb_var variables
 * @param fd Stream the pieces are printed to.
 * @param exprs The expressions, one entry per variable.
 * @param set The domain, which names the variables.
 * @param nb_var Number of variables to print.
 */
void trahrhe_codegen_print_expressions(FILE *fd,
									   const trahrhe_expr_list_t *exprs,
									   __isl_keep isl_set *set, int nb_var);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* TRAHRHE_CODEGEN_H */
