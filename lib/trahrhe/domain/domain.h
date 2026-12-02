#ifndef TRAHRHE_DOMAIN_DOMAIN_H
#define TRAHRHE_DOMAIN_DOMAIN_H

/*
 * Transformations of the input domain whose cardinality (isl_set_card) gives
 * the polynomials of trahrhe.
 *
 * Param layout of a tiling domain of level L, for an input domain with params
 * P (nb_param of them) and vars x_0 .. x_{n-1}:
 *
 *   [ P..., lb<x_0>, ub<x_0>, ..., lb<x_{L-1}>, ub<x_{L-1}> ]
 *
 * and the layout of its ranking domain appends the reference point:
 *
 *   [ <params of the tiling domain>, x_L, x_0, ..., x_{n-1} ]
 */

#include <isl/set.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
	TRAHRHE_LOWER_BOUND = 0,
	TRAHRHE_UPPER_BOUND = 1
} trahrhe_bound_t;

/* Position of the param lb<x_i> or ub<x_i> in a tiling domain */
static inline int trahrhe_tiling_param_pos(int nb_param, int i,
										   trahrhe_bound_t bound) {
	return nb_param + 2 * i + (int)bound;
}

/* Number of params of a tiling domain of level `level` */
static inline int trahrhe_tiling_nb_params(int nb_param, int level) {
	return nb_param + 2 * level;
}

/*
 * The domain whose cardinality is the ranking polynomial of `domain`.
 *
 * The vars of `domain` become params too (same names, after the params of
 * `domain`): they are the reference point x. The vars are the counted points
 * y:
 *
 *   { [y] : y in domain and x in domain and y <<= x }
 *
 * so the rank of x is the number of points lexicographically before it, x
 * included (it starts at 1).
 *
 * Returns NULL if `domain` has no vars.
 */
__isl_give isl_set *trahrhe_ranking_domain(__isl_take isl_set *domain);

/*
 * The domain of tiling level `level` (1 <= level < number of vars): the
 * points of `domain` in the tile lb<x_i> <= x_i <= ub<x_i> (i < level), with
 * the bounds of each tile within those of the domain:
 *
 *   lb<x_i> <= ub<x_i>
 *   dim_min_i(domain) <= lb<x_i>
 *   ub<x_i> <= dim_max_i(domain)
 *
 * and x_level moved to the first var, so that the ranking counts on it.
 *
 * Returns NULL if `level` is out of range.
 */
__isl_give isl_set *trahrhe_tiling_domain(__isl_take isl_set *domain,
										  int level);

#ifdef __cplusplus
} // extern "C"
#endif

#endif // TRAHRHE_DOMAIN_DOMAIN_H
