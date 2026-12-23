#ifndef TRAHRHE_COUNT_COUNT_H
#define TRAHRHE_COUNT_COUNT_H

/*
 * Parametric counting of the integer points of a set: the Ehrhart
 * quasi-polynomials that the rest of trahrhe works on.
 *
 * trahrhe_set_card() is the counter selected at build time
 * (TRAHRHE_COUNT_BACKEND): barvinok's isl_set_card, the interpolation
 * counter of interp.c, which only needs isl, or PolyLib's Ehrhart
 * polynomials (polylib.c).
 */

#include <isl/polynomial.h>
#include <isl/set.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Number of integer points of `set` as a function of its params, with
 * the selected backend.
 * @param set The set, taken.
 * @return A piecewise quasi-polynomial on the params space of `set`, zero
 * outside its pieces; NULL on error.
 */
__isl_give isl_pw_qpolynomial *trahrhe_set_card(__isl_take isl_set *set);

/**
 * @brief trahrhe_set_card() with the interpolation counter (plain isl).
 *
 * In each chamber of the parametric vertices of (the lifted) `set`, the count
 * is a polynomial on each residue class of the params modulo the denominators
 * of the vertices. It is interpolated exactly from counts of fixed instances,
 * on a simplex lattice of the class.
 */
__isl_give isl_pw_qpolynomial *trahrhe_set_card_interp(__isl_take isl_set *set);

/**
 * @brief trahrhe_set_card() with PolyLib (Polyhedron_Enumerate). Only defined
 * when trahrhe is built with the polylib backend.
 */
__isl_give isl_pw_qpolynomial *trahrhe_set_card_polylib(__isl_take isl_set *set);

/**
 * @brief trahrhe_set_card() with barvinok (isl_set_card). Only defined when
 * trahrhe is built with barvinok (TRAHRHE_WITH_BARVINOK).
 */
__isl_give isl_pw_qpolynomial *
trahrhe_set_card_barvinok(__isl_take isl_set *set);

#ifdef __cplusplus
}
#endif

#endif /* TRAHRHE_COUNT_COUNT_H */
