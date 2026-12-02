#ifndef TRAHRHE_CODEGEN_INTERNAL_H
#define TRAHRHE_CODEGEN_INTERNAL_H

/* Shared by the files of lib/trahrhe/codegen/ */

#if !defined(__cplusplus) &&                                                   \
	!(defined(__STDC_VERSION__) && (__STDC_VERSION__ >= 202300L))
#ifndef nullptr
#define nullptr NULL
#endif
#endif

#include <stdbool.h>
#include <stdio.h>

#include <isl/aff.h>
#include <isl/polynomial.h>
#include <isl/set.h>

#include <trahrhe/expr.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Print the names of dims [first, first + n) of `type` of `set`, each one
 * preceded by `sep` (except the first when !lead) and then by `prefix`
 * (e.g. "long int ").
 */
void trahrhe_emit_names(FILE *f, __isl_keep isl_set *set,
						enum isl_dim_type type, unsigned first, unsigned n,
						const char *sep, const char *prefix, bool lead);

typedef enum {
	TRAHRHE_POLY_EHRHART, /* Ehrhart(params) */
	TRAHRHE_POLY_RANKING, /* Ranking(dims, params) */
} trahrhe_poly_kind_t;

/*
 * Emit the C function of an Ehrhart or ranking polynomial of `set`:
 * "Ehrhart"/"Ranking", or "<dim0>_Ehrhart"/"<dim0>_Ranking" for a tiling
 * level.
 */
int trahrhe_emit_polynomial(FILE *f, trahrhe_poly_kind_t kind, bool tiling,
							__isl_keep isl_pw_qpolynomial *pwqp,
							__isl_keep isl_set *set);

/* Emit <dim0>_Ehrhart_max(program params): the maximum of the tiling Ehrhart
 * polynomial over the bands of width 1 (see pw.c). */
int trahrhe_emit_ehrhart_max(FILE *f, __isl_keep isl_pw_qpolynomial *ehrhart,
							 __isl_keep isl_set *set, int nb_prog_param);

/* Emit `depth` tabs */
void trahrhe_emit_indent(FILE *f, unsigned depth);

/* Emit the statements "var = <pa>;" (an if / else if / else chain when pa
 * has several pieces), indented by `depth` tabs. */
int trahrhe_emit_assign(FILE *f, unsigned depth, const char *var,
						__isl_keep isl_pw_aff *pa);

/*
 * Emit the inverse of the ranking polynomial for one variable: the
 * dichotomic search, or, when `expr` has closed forms, the closed forms
 * checked against the dichotomic search.
 * mode 0: tiling level, the variable is dim 0 and all the others are inner;
 * mode k > 0: no tiling, the variable is dim k - 1 and dims < k - 1 are
 * arguments.
 */
int trahrhe_emit_inverse(FILE *f, __isl_keep isl_set *set,
						 const trahrhe_expr_t *expr, unsigned mode);

/* C text of a rank bound of a closed form: the value of the FIRST piece of
 * pwqp (see TODO.md, 1.). malloc'd, NULL on error. */
char *trahrhe_rank_bound_to_c(__isl_keep isl_pw_qpolynomial *pwqp);

/* C condition equivalent to the parameter set `set` ("1" for the universe).
 * malloc'd, NULL on error. */
char *trahrhe_set_to_c_cond(__isl_keep isl_set *set);

#ifdef __cplusplus
} // extern "C"
#endif

#endif // TRAHRHE_CODEGEN_INTERNAL_H
