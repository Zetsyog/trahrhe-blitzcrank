/**
 * @file
 * The domain of a tiling level (see domain.h)
 */
#include <stdbool.h>
#include <stdlib.h>

#include <isl/aff.h>
#include <isl/constraint.h>
#include <isl/local_space.h>
#include <isl/set.h>
#include <isl/space.h>

#include <trahrhe/domain/domain.h>
#include <trahrhe/util.h>

/**
 * @brief Name the params lb<x_i>, ub<x_i> of `set` after the var x_i of
 * `domain`
 * @param set The tiling domain, taken.
 * @param domain The input domain.
 * @param nb_param Number of params of the input domain.
 * @param level The tiling level.
 * @return The renamed set, NULL on error.
 */
static __isl_give isl_set *name_bound_params(__isl_take isl_set *set,
											 __isl_keep isl_set *domain,
											 int nb_param, int level) {
	for (int i = 0; i < level; i++) {
		const char *x = isl_set_get_dim_name(domain, isl_dim_set, i);
		if (x == NULL) {
			return isl_set_free(set);
		}
		char *lb = trahrhe_asprintf("lb%s", x);
		char *ub = trahrhe_asprintf("ub%s", x);
		set = isl_set_set_dim_name(
			set, isl_dim_param,
			trahrhe_tiling_param_pos(nb_param, i, TRAHRHE_LOWER_BOUND), lb);
		set = isl_set_set_dim_name(
			set, isl_dim_param,
			trahrhe_tiling_param_pos(nb_param, i, TRAHRHE_UPPER_BOUND), ub);
		free(lb);
		free(ub);
	}
	return set;
}

/**
 * @brief lo <= hi, with lo and hi each a var (isl_dim_set) or a param
 * @param set The set, taken.
 * @param lo_type Type of lo.
 * @param lo Position of lo.
 * @param hi_type Type of hi.
 * @param hi Position of hi.
 * @return The set with the constraint, NULL on error.
 */
static __isl_give isl_set *add_le(__isl_take isl_set *set,
								  enum isl_dim_type lo_type, int lo,
								  enum isl_dim_type hi_type, int hi) {
	isl_constraint *c = isl_constraint_alloc_inequality(
		isl_local_space_from_space(isl_set_get_space(set)));
	c = isl_constraint_set_coefficient_si(c, hi_type, hi, 1);
	c = isl_constraint_set_coefficient_si(c, lo_type, lo, -1);
	return isl_set_add_constraint(set, c);
}

/**
 * @brief `set` restricted to param >= bound (`lower`) or param <= bound, where
 * `bound` is a pw_aff on the params of the input domain (dim_min / dim_max),
 * on the params where it is defined
 * @param set The set, taken.
 * @param param Position of the param.
 * @param bound The bound, taken.
 * @param lower true for param >= bound, false for param <= bound.
 * @return The restricted set, NULL on error.
 */
static __isl_give isl_set *restrict_param(__isl_take isl_set *set, int param,
										  __isl_take isl_pw_aff *bound,
										  bool lower) {
	isl_space *params = isl_space_params(isl_set_get_space(set));
	isl_pw_aff *var = isl_pw_aff_var_on_domain(
		isl_local_space_from_space(isl_space_copy(params)), isl_dim_param,
		param);
	bound = isl_pw_aff_align_params(bound, params);
	isl_set *cond =
		lower ? isl_pw_aff_ge_set(var, bound) : isl_pw_aff_le_set(var, bound);
	return isl_set_intersect_params(set, cond);
}

__isl_give isl_set *trahrhe_tiling_domain(__isl_take isl_set *domain,
										  int level) {
	isl_size nb_var = isl_set_dim(domain, isl_dim_set);
	isl_size nb_param = isl_set_dim(domain, isl_dim_param);
	if (nb_var < 0 || nb_param < 0 || level < 1 || level >= nb_var) {
		isl_set_free(domain);
		return NULL;
	}

	isl_set *set =
		isl_set_add_dims(isl_set_copy(domain), isl_dim_param, 2 * level);
	set = name_bound_params(set, domain, nb_param, level);

	for (int i = 0; i < level; i++) {
		int lb = trahrhe_tiling_param_pos(nb_param, i, TRAHRHE_LOWER_BOUND);
		int ub = trahrhe_tiling_param_pos(nb_param, i, TRAHRHE_UPPER_BOUND);

		/* lb <= x_i <= ub, lb <= ub */
		set = add_le(set, isl_dim_param, lb, isl_dim_set, i);
		set = add_le(set, isl_dim_set, i, isl_dim_param, ub);
		set = add_le(set, isl_dim_param, lb, isl_dim_param, ub);

		/* dim_min_i(domain) <= lb, ub <= dim_max_i(domain) */
		set = restrict_param(set, lb, isl_set_dim_min(isl_set_copy(domain), i),
							 true);
		set = restrict_param(set, ub, isl_set_dim_max(isl_set_copy(domain), i),
							 false);
	}
	isl_set_free(domain);

	/* x_level first: isl cannot move dims within the vars, so through the
	 * params */
	isl_size np = isl_set_dim(set, isl_dim_param);
	set = isl_set_move_dims(set, isl_dim_param, np, isl_dim_set, level, 1);
	set = isl_set_move_dims(set, isl_dim_set, 0, isl_dim_param, np, 1);
	return set;
}
