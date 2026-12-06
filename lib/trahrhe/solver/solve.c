#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>

#include <isl/aff.h>
#include <isl/polynomial.h>
#include <isl/printer.h>
#include <isl/set.h>
#include <isl/val.h>

#include <trahrhe/expr.h>
#include <trahrhe/solver/poly.h>
#include <trahrhe/solver/real_roots.h>
#include <trahrhe/solver/solve.h>

/**
 * @brief In a piece of the ranking polynomial, the parameters are
 *
 *   [domain params (nb_param) | outer dims | main dim | inner dims]
 *                               ^ nb_param   ^ main     ^ main + 1
 *
 * main = nb_param + dimension.
 */
struct trahrhe_solve_data {
	unsigned nb_param;
	unsigned nb_dim;
	unsigned dimension;
	size_t tile_level;
	/** @brief pieces computed so far */
	trahrhe_expr_t *expr;
	/** @brief set when an expression could not be computed */
	bool error;
};

static unsigned trahrhe_main_pos(const struct trahrhe_solve_data *data) {
	return data->nb_param + data->dimension;
}

/**
 * @brief The part of a piece that the generated code reads besides the value
 */
struct trahrhe_piece_bounds {
	/** @brief ranking polynomial at the lexmin / lexmax of the piece */
	isl_pw_qpolynomial *rank_min;
	isl_pw_qpolynomial *rank_max;
	/** @brief constraints of the piece on the parameters and outer dims */
	isl_set *domain;
	/** @brief the same, with the main dim */
	isl_set *check;
};

static void trahrhe_piece_bounds_clear(struct trahrhe_piece_bounds *b) {
	isl_pw_qpolynomial_free(b->rank_min);
	isl_pw_qpolynomial_free(b->rank_max);
	isl_set_free(b->domain);
	isl_set_free(b->check);
	*b = (struct trahrhe_piece_bounds){0};
}

static struct trahrhe_piece_bounds
trahrhe_piece_bounds(__isl_keep isl_set *set, __isl_keep isl_qpolynomial *qp,
					 const struct trahrhe_solve_data *data) {
	struct trahrhe_piece_bounds b;
	unsigned n_param = isl_set_dim(set, isl_dim_param);
	unsigned n_dims = n_param - data->nb_param;
	unsigned main = trahrhe_main_pos(data);

	/* the dims back as set dimensions, to take the lexmin / lexmax */
	isl_qpolynomial *qp_dims =
		isl_qpolynomial_move_dims(isl_qpolynomial_copy(qp), isl_dim_in, 0,
								  isl_dim_param, data->nb_param, n_dims);
	isl_set *set_dims =
		isl_set_move_dims(isl_set_copy(set), isl_dim_set, 0, isl_dim_param,
						  data->nb_param, n_dims);

	/* (no isl_take of set_dims among the arguments of a call that also
	 * copies it: the evaluation order of arguments is unspecified) */
	isl_set *lexmin = isl_set_lexmin(isl_set_copy(set_dims));
	isl_set *lexmax = isl_set_lexmax(isl_set_copy(set_dims));
	b.rank_min = isl_pw_qpolynomial_intersect_domain(
		isl_pw_qpolynomial_alloc(isl_set_copy(set_dims),
								 isl_qpolynomial_copy(qp_dims)),
		lexmin);
	b.rank_max = isl_pw_qpolynomial_intersect_domain(
		isl_pw_qpolynomial_alloc(set_dims, qp_dims), lexmax);

	b.domain = isl_set_project_out(isl_set_copy(set), isl_dim_param, main,
								   n_param - main);
	b.check = isl_set_project_out(isl_set_copy(set), isl_dim_param, main + 1,
								  n_param - main - 1);
	return b;
}

static isl_stat trahrhe_take_last_aff(__isl_take isl_set *set,
									  __isl_take isl_aff *aff, void *user) {
	isl_aff **last = user;
	isl_aff_free(*last);
	*last = aff;
	isl_set_free(set);
	return isl_stat_ok;
}

/**
 * @brief Lexmin of the inner dims of the piece, as affine expressions of the
 * parameters up to the main dim. When the lexmin is piecewise, its last
 * piece is used (as the legacy solver did).
 * @param set Domain of the piece.
 * @param main Position of the main dim among the parameters of set.
 * @param n_inner Number of inner dims, after the main dim.
 * @return An array of n_inner affs (nullptr entries on failure).
 */
static isl_aff **trahrhe_inner_lexmin(__isl_keep isl_set *set, unsigned main,
									  unsigned n_inner) {
	isl_aff **affs = calloc(n_inner > 0 ? n_inner : 1, sizeof(*affs));
	if (affs == nullptr) {
		fprintf(stderr, "Error: out of memory\n");
		exit(EXIT_FAILURE);
	}
	isl_set *inner = isl_set_lexmin(isl_set_move_dims(
		isl_set_copy(set), isl_dim_set, 0, isl_dim_param, main + 1, n_inner));
	for (unsigned i = 0; i < n_inner; i++) {
		isl_pw_aff *min = isl_set_dim_min(isl_set_copy(inner), i);
		isl_pw_aff_foreach_piece(min, trahrhe_take_last_aff, &affs[i]);
		isl_pw_aff_free(min);
	}
	isl_set_free(inner);
	return affs;
}

static void trahrhe_affs_free(isl_aff **affs, unsigned n) {
	for (unsigned i = 0; i < n; i++) {
		isl_aff_free(affs[i]);
	}
	free(affs);
}

static char *trahrhe_pw_aff_to_c(__isl_keep isl_pw_aff *pa) {
	isl_printer *p = isl_printer_to_str(isl_pw_aff_get_ctx(pa));
	p = isl_printer_set_output_format(p, ISL_FORMAT_C);
	p = isl_printer_print_pw_aff(p, pa);
	char *str = isl_printer_get_str(p);
	isl_printer_free(p);
	return str;
}

/**
 * @brief The ranking polynomial does not depend on the main dim on this piece:
 * the main dim must be fixed by the piece (an equality).
 * @param set Domain of the piece.
 * @param data The inverted dimension.
 * @return The value of the main dim as a C expression, or nullptr.
 */
static char *trahrhe_fixed_main_value(__isl_keep isl_set *set,
									  const struct trahrhe_solve_data *data) {
	isl_set *main_set =
		isl_set_move_dims(isl_set_copy(set), isl_dim_set, 0, isl_dim_param,
						  trahrhe_main_pos(data), 1);
	/* with tiling, the value may only depend on the parameters and the
	 * tile bounds, not on the other dims */
	if (data->tile_level > 0) {
		main_set = isl_set_project_out(main_set, isl_dim_param, data->nb_param,
									   data->nb_dim - 1);
	}
	isl_pw_aff *min = isl_set_dim_min(isl_set_copy(main_set), 0);
	isl_pw_aff *max = isl_set_dim_max(main_set, 0);
	char *value = nullptr;
	if (isl_pw_aff_is_equal(min, max) == isl_bool_true &&
		isl_pw_aff_n_piece(min) > 0) {
		value = trahrhe_pw_aff_to_c(min);
	}
	isl_pw_aff_free(min);
	isl_pw_aff_free(max);
	return value;
}

/**
 * @brief isl_pw_qpolynomial_foreach_piece() callback: one piece of the ranking
 * @param set Domain of the piece, taken.
 * @param qp Ranking polynomial on the piece, taken.
 * @param user The struct trahrhe_solve_data.
 * @return isl_stat_ok, or isl_stat_error once data->error is set.
 */
static isl_stat trahrhe_solve_piece(__isl_take isl_set *set,
									__isl_take isl_qpolynomial *qp,
									void *user) {
	struct trahrhe_solve_data *data = user;
	unsigned main = trahrhe_main_pos(data);
	unsigned n_param = isl_set_dim(set, isl_dim_param);
	unsigned n_inner = n_param - main - 1;
	struct trahrhe_piece_bounds b = trahrhe_piece_bounds(set, qp, data);
	char *value = nullptr;
	isl_aff **lexmin = nullptr;
	trahrhe_univariate_t poly = {0, nullptr};
	int rc = 0;

	/* the main dim is a constant of the piece */
	isl_val *fixed = isl_set_plain_get_val_if_fixed(set, isl_dim_param, main);
	if (fixed != nullptr && isl_val_is_nan(fixed) == isl_bool_false) {
		value = isl_val_to_str(fixed);
		isl_val_free(fixed);
		rc = trahrhe_expr_add_piece(data->expr, b.rank_min, b.rank_max,
									b.domain, b.check, value);
		b = (struct trahrhe_piece_bounds){0};
		goto done;
	}
	isl_val_free(fixed);

	if (trahrhe_qpolynomial_has_divs(qp) != 0) {
		fprintf(stderr, "Warning: Trahrhe expressions cannot be computed with "
						"periodic coefficients in ranking polynomials (not yet "
						"implemented). Please relaunch with dichotomous search "
						"instead of trahrhe expressions.\n");
		rc = -1;
		goto done;
	}

	/* the ranking polynomial at the first point where the main dim takes
	 * a given value: a polynomial in the main dim */
	lexmin = trahrhe_inner_lexmin(set, main, n_inner);
	for (unsigned i = 0; i < n_inner; i++) {
		if (lexmin[i] == nullptr) {
			/* no closed form for this piece */
			goto done;
		}
	}
	isl_qpolynomial *first = trahrhe_qpolynomial_substitute_params(
		isl_qpolynomial_copy(qp), main + 1, n_inner, lexmin);
	if (first == nullptr ||
		trahrhe_univariate_from_qpolynomial(first, main, &poly) != 0) {
		isl_qpolynomial_free(first);
		fprintf(stderr, "Error: could not solve ranking polynomial\n");
		rc = -1;
		goto done;
	}
	isl_qpolynomial_free(first);

	if (poly.degree == 0) {
		value = trahrhe_fixed_main_value(set, data);
		if (value == nullptr) {
			fprintf(stderr, "Error: Failed to find a constant value to return "
							"for the trahrhe expression (case with no root)\n");
			fprintf(stderr, "Alternative: Use dichotomy\n");
			rc = -1;
			goto done;
		}
		rc = trahrhe_expr_add_piece(data->expr, b.rank_min, b.rank_max,
									b.domain, b.check, value);
		b = (struct trahrhe_piece_bounds){0};
	} else if (poly.degree <= TRAHRHE_MAX_DEGREE) {
		rc = trahrhe_expr_add_polynomial_piece(data->expr, b.rank_min,
											   b.rank_max, b.domain, b.check,
											   poly.degree, poly.coeffs);
		b = (struct trahrhe_piece_bounds){0};
	}
	/* degree > TRAHRHE_MAX_DEGREE: no closed form for this piece, the
	 * generated code falls back to the dichotomic search */

done:
	if (rc != 0) {
		data->error = true;
	}
	free(value);
	trahrhe_univariate_clear(&poly);
	if (lexmin != nullptr) {
		trahrhe_affs_free(lexmin, n_inner);
	}
	trahrhe_piece_bounds_clear(&b);
	isl_set_free(set);
	isl_qpolynomial_free(qp);
	return data->error ? isl_stat_error : isl_stat_ok;
}

trahrhe_expr_t *trahrhe_solve_ranking(__isl_take isl_set *domain,
									  __isl_keep isl_pw_qpolynomial *ranking,
									  int dimension, size_t tile_level,
									  bool *error) {
	struct trahrhe_solve_data data = {
		.nb_param = isl_set_dim(domain, isl_dim_param),
		.nb_dim = isl_set_dim(domain, isl_dim_set),
		.dimension = dimension,
		.tile_level = tile_level,
		.expr = trahrhe_expr_alloc(),
		.error = false,
	};
	isl_set_free(domain);

	isl_stat status =
		isl_pw_qpolynomial_foreach_piece(ranking, trahrhe_solve_piece, &data);
	if (status != isl_stat_ok || data.error) {
		trahrhe_expr_free(data.expr);
		if (error != nullptr) {
			*error = true;
		}
		return nullptr;
	}
	if (trahrhe_expr_n_piece(data.expr) == 0) {
		/* no closed form: the dichotomic search is used */
		trahrhe_expr_free(data.expr);
		return nullptr;
	}
	return data.expr;
}
