#ifndef TRAHRHE_COUNT_INTERNAL_H
#define TRAHRHE_COUNT_INTERNAL_H

/*
 * Helpers shared by the counters of lib/trahrhe/count/ that build
 * quasi-polynomials themselves (interpolation, PolyLib).
 */

#include <isl/aff.h>
#include <isl/polynomial.h>
#include <isl/space.h>

/**
 * @brief Indicator of the residue r of `aff` modulo `mod`, as a
 * quasi-polynomial: the Lagrange basis polynomial
 *
 *   prod_{s != r, 0 <= s < mod} ((aff mod mod) - s) / (r - s)
 *
 * which is 1 when aff = r (mod mod) and 0 otherwise.
 * @param params Space of the domain (the params space).
 * @param aff An affine function on that space, taken.
 * @param mod The modulus (>= 1).
 * @param r The residue, 0 <= r < mod.
 * @return The indicator, NULL on error.
 */
__isl_give isl_qpolynomial *
trahrhe_qp_residue_indicator(__isl_keep isl_space *params,
							 __isl_take isl_aff *aff, long mod, long r);

#endif /* TRAHRHE_COUNT_INTERNAL_H */
