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

/**
 * @brief Position of the param lb<x_i> or ub<x_i> in a tiling domain
 * @param nb_param Number of params of the input domain.
 * @param i Index of the var x_i.
 * @param bound Lower (lb) or upper (ub) bound.
 * @return The position of the param.
 */
static inline int trahrhe_tiling_param_pos(int nb_param, int i,
										   trahrhe_bound_t bound) {
	return nb_param + 2 * i + (int)bound;
}

/**
 * @brief Number of params of a tiling domain of level `level`
 * @param nb_param Number of params of the input domain.
 * @param level The tiling level.
 * @return The number of params.
 */
static inline int trahrhe_tiling_nb_params(int nb_param, int level) {
	return nb_param + 2 * level;
}

/**
 * @brief The domain whose cardinality is the ranking polynomial of `domain`.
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
 * @param domain The input domain, taken.
 * @return The ranking domain, NULL if `domain` has no vars or on error.
 */
__isl_give isl_set *trahrhe_ranking_domain(__isl_take isl_set *domain);

/**
 * @brief The domain of tiling level `level` (1 <= level < number of vars): the
 * points of `domain` in the tile lb<x_i> <= x_i <= ub<x_i> (i < level), with
 * the bounds of each tile within those of the domain:
 *
 *   lb<x_i> <= ub<x_i>
 *   dim_min_i(domain) <= lb<x_i>
 *   ub<x_i> <= dim_max_i(domain)
 *
 * and x_level moved to the first var, so that the ranking counts on it.
 *
 * @param domain The input domain, taken.
 * @param level The tiling level.
 * @return The tiling domain, NULL if `level` is out of range or on error.
 */
__isl_give isl_set *trahrhe_tiling_domain(__isl_take isl_set *domain,
										  int level);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* TRAHRHE_DOMAIN_DOMAIN_H */
