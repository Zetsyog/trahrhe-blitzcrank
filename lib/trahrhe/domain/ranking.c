/**
 * @file
 * The domain whose cardinality is the ranking polynomial (see domain.h)
 */
#include <stdbool.h>

#include <isl/constraint.h>
#include <isl/local_space.h>
#include <isl/set.h>
#include <isl/space.h>

#include <trahrhe/domain/domain.h>

/**
 * @brief `set` with params [P, x] and vars y, restricted to the disjunct `i` of
 * y <<= x:
 *
 *   y_j = x_j for j < i, and y_i < x_i (y_i <= x_i if `last`)
 *
 * @param set The set, taken.
 * @param nb_param Number of params P.
 * @param i Index of the disjunct.
 * @param last Whether i is the last var.
 * @return The restricted set, NULL on error.
 */
static __isl_give isl_set *lex_disjunct(__isl_take isl_set *set, int nb_param,
										int i, bool last) {
	isl_local_space *ls = isl_local_space_from_space(isl_set_get_space(set));

	for (int j = 0; j < i; j++) {
		isl_constraint *c =
			isl_constraint_alloc_equality(isl_local_space_copy(ls));
		c = isl_constraint_set_coefficient_si(c, isl_dim_param, nb_param + j,
											  1);
		c = isl_constraint_set_coefficient_si(c, isl_dim_set, j, -1);
		set = isl_set_add_constraint(set, c);
	}

	/* x_i - y_i - 1 >= 0, or x_i - y_i >= 0 for the last var */
	isl_constraint *c = isl_constraint_alloc_inequality(ls);
	c = isl_constraint_set_coefficient_si(c, isl_dim_param, nb_param + i, 1);
	c = isl_constraint_set_coefficient_si(c, isl_dim_set, i, -1);
	c = isl_constraint_set_constant_si(c, last ? 0 : -1);
	return isl_set_add_constraint(set, c);
}

__isl_give isl_set *trahrhe_ranking_domain(__isl_take isl_set *domain) {
	isl_size nb_var = isl_set_dim(domain, isl_dim_set);
	isl_size nb_param = isl_set_dim(domain, isl_dim_param);
	if (nb_var <= 0 || nb_param < 0) {
		isl_set_free(domain);
		return NULL;
	}

	/* the reference point x: the vars of `domain` moved to the params */
	isl_set *ref = isl_set_move_dims(isl_set_copy(domain), isl_dim_param,
									 nb_param, isl_dim_set, 0, nb_var);

	/* the counted points y, with the params of `ref` */
	isl_set *points = isl_set_add_dims(domain, isl_dim_param, nb_var);
	for (int i = 0; i < nb_var; i++) {
		points = isl_set_set_dim_id(
			points, isl_dim_param, nb_param + i,
			isl_set_get_dim_id(ref, isl_dim_param, nb_param + i));
	}
	points = isl_set_intersect_params(points, ref);

	isl_set *result = NULL;
	for (int i = 0; i < nb_var; i++) {
		isl_set *d =
			lex_disjunct(isl_set_copy(points), nb_param, i, i == nb_var - 1);
		result = result ? isl_set_union(result, d) : d;
	}
	isl_set_free(points);
	return result;
}
