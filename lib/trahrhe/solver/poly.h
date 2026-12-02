#ifndef TRAHRHE_SOLVER_POLY_H
#define TRAHRHE_SOLVER_POLY_H

#include <isl/aff.h>
#include <isl/polynomial.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * A quasi-polynomial seen as a polynomial in one of its parameters x:
 * coeffs[0] + coeffs[1] x + ... + coeffs[degree] x^degree, each coefficient
 * printed as a C expression of type long double over the other parameters.
 */
typedef struct trahrhe_univariate {
	int degree;
	/* degree + 1 malloc'd strings, "0.0L" for a zero coefficient */
	char **coeffs;
} trahrhe_univariate_t;

/*
 * Coefficients of qp in its parameter at position pos.
 * Fails (returns -1) when qp has integer divisions (periodic coefficients).
 * On success, release *poly with trahrhe_univariate_clear().
 */
int trahrhe_univariate_from_qpolynomial(__isl_keep isl_qpolynomial *qp,
										unsigned pos,
										trahrhe_univariate_t *poly);

void trahrhe_univariate_clear(trahrhe_univariate_t *poly);

/*
 * Replace the n parameters of qp starting at first by the affine
 * expressions subs[0..n-1], whose parameters are aligned to those of qp by
 * name.
 */
__isl_give isl_qpolynomial *
trahrhe_qpolynomial_substitute_params(__isl_take isl_qpolynomial *qp,
									  unsigned first, unsigned n,
									  __isl_keep isl_aff **subs);

/* true if qp has integer divisions, -1 on error */
int trahrhe_qpolynomial_has_divs(__isl_keep isl_qpolynomial *qp);

#ifdef __cplusplus
}
#endif

#endif // TRAHRHE_SOLVER_POLY_H
