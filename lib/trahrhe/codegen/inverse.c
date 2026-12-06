/**
 * @file
 * Inverse of the ranking polynomial for one variable (the "trahrhe"
 * functions): dichotomic search, and closed forms (-n) checked against it.
 */

#include <stdlib.h>

#include <isl/constraint.h>
#include <isl/local_space.h>
#include <isl/space.h>

#include <trahrhe/codegen/internal.h>
#include <trahrhe/codegen/isl_c.h>
#include <trahrhe/solver/emit.h>
#include <trahrhe/util.h>

/** @brief The variable inverted by the functions being generated */
typedef struct {
	isl_set *set;
	unsigned mode;		  /**< see trahrhe_emit_inverse() */
	unsigned main;		  /**< its dim */
	unsigned nb_var;	  /**< dims of set */
	unsigned nb_outer;	  /**< dims before main passed as arguments */
	const char *main_var; /**< its name */
	char *base;			  /**< "<main>_trahrhe_<main>" or "trahrhe_<main>" */
	char *ranking;		  /**< "<main>_Ranking" or "Ranking" */
} inverse_t;

static int inverse_init(inverse_t *inv, isl_set *set, unsigned mode) {
	isl_size nb_var = isl_set_dim(set, isl_dim_set);
	if (nb_var < 0 || (mode > 0 && mode > (unsigned)nb_var) || nb_var == 0) {
		fprintf(stderr, "Error: Failed to get the dimensions of the domain\n");
		return -1;
	}
	inv->set = set;
	inv->mode = mode;
	inv->main = mode == 0 ? 0 : mode - 1;
	inv->nb_var = nb_var;
	inv->nb_outer = mode > 1 ? mode - 1 : 0;
	inv->main_var = isl_set_get_dim_name(set, isl_dim_set, inv->main);
	if (mode == 0) {
		inv->base =
			trahrhe_asprintf("%s_trahrhe_%s", inv->main_var, inv->main_var);
		inv->ranking = trahrhe_asprintf("%s_Ranking", inv->main_var);
	} else {
		inv->base = trahrhe_asprintf("trahrhe_%s", inv->main_var);
		inv->ranking = trahrhe_asprintf("Ranking");
	}
	return 0;
}

static void inverse_clear(inverse_t *inv) {
	free(inv->base);
	free(inv->ranking);
}

/**
 * @brief The arguments after "pc" (or "m"): the enclosing dims (no tiling) then
 * the parameters, each as ", long int x" when `typed`, ", x" otherwise.
 * @param f Stream the code is written to.
 * @param inv The inverted variable.
 * @param typed Whether to write the parameter types (declaration) or not
 * (call).
 */
static void emit_outer_args(FILE *f, const inverse_t *inv, bool typed) {
	const char *prefix = typed ? "long int " : "";
	trahrhe_emit_names(f, inv->set, isl_dim_set, 0, inv->nb_outer, ", ", prefix,
					   true);
	trahrhe_emit_names(f, inv->set, isl_dim_param, 0,
					   isl_set_dim(inv->set, isl_dim_param), ", ", prefix,
					   true);
}

/**
 * @brief "<ranking>(dims with main replaced by `main_value`, params)"
 * @param f Stream the code is written to.
 * @param inv The inverted variable.
 * @param main_value C expression passed for the main variable.
 */
static void emit_ranking_call(FILE *f, const inverse_t *inv,
							  const char *main_value) {
	fprintf(f, "%s(", inv->ranking);
	for (unsigned d = 0; d < inv->nb_var; d++) {
		fprintf(f, "%s%s", d == 0 ? "" : ", ",
				d == inv->main
					? main_value
					: isl_set_get_dim_name(inv->set, isl_dim_set, d));
	}
	trahrhe_emit_names(f, inv->set, isl_dim_param, 0,
					   isl_set_dim(inv->set, isl_dim_param), ", ", "", true);
	fprintf(f, ")");
}

/**
 * @brief "/ ****** name ****** /" and
 * "static inline long int name(long int pc..."
 * @param f Stream the code is written to.
 * @param inv The inverted variable.
 * @param name Name of the function.
 */
static void emit_pc_function_start(FILE *f, const inverse_t *inv,
								   const char *name) {
	fprintf(f,
			"/************************************** %s "
			"**************************************/\n"
			"static inline long int %s(long int pc",
			name, name);
	emit_outer_args(f, inv, true);
	fprintf(f, ")\n{\n");
}

/**
 * @brief Min (or max) of the main variable, as a function of the parameters
 * and, without tiling, of the enclosing dimensions
 * @param inv The inverted variable.
 * @param max true for the max, false for the min.
 * @return The bound, NULL on error.
 */
static __isl_give isl_pw_aff *main_var_bound(const inverse_t *inv, bool max) {
	isl_set *set = isl_set_copy(inv->set);
	if (inv->mode != 0) {
		isl_size nb_param = isl_set_dim(set, isl_dim_param);
		set = isl_set_move_dims(set, isl_dim_param, nb_param, isl_dim_set, 0,
								inv->nb_outer);
	}
	return max ? isl_set_dim_max(set, 0) : isl_set_dim_min(set, 0);
}

static int emit_main_var_bound(FILE *f, const inverse_t *inv, bool max,
							   const char *var) {
	isl_pw_aff *bound = main_var_bound(inv, max);
	int rc = trahrhe_emit_assign(f, 1, var, bound);
	isl_pw_aff_free(bound);
	return rc;
}

/**
 * @brief Emit the assignments of the dimensions inner to the main variable to
 * the lexicographically first point of the domain where main variable == m (a
 * variable named "m" must exist in the generated code), indented by `depth`.
 * @param f Stream the code is written to.
 * @param inv The inverted variable.
 * @param depth Indentation, in tabs.
 * @return 0 on success, -1 on error.
 */
static int emit_inner_lexmin(FILE *f, const inverse_t *inv, unsigned depth) {
	isl_size nb_param = isl_set_dim(inv->set, isl_dim_param);

	/* main variable = m, m a new parameter */
	isl_set *set = isl_set_add_dims(isl_set_copy(inv->set), isl_dim_param, 1);
	set = isl_set_set_dim_name(set, isl_dim_param, nb_param, "m");
	isl_constraint *c = isl_constraint_alloc_equality(
		isl_local_space_from_space(isl_set_get_space(set)));
	c = isl_constraint_set_coefficient_si(c, isl_dim_set, inv->main, 1);
	c = isl_constraint_set_coefficient_si(c, isl_dim_param, nb_param, -1);
	set = isl_set_add_constraint(set, c);

	int rc = 0;
	if (inv->mode == 0) {
		/* The inner dims must be instantiated at the LEXICOGRAPHICALLY FIRST
		 * point of the domain at main_var = m -- i.e. each dim at its minimum
		 * with the PRECEDING dims already fixed at theirs.
		 *
		 * isl_set_dim_min(set, j) projects the other dims out, so it minimises
		 * dim j over their whole range. That is wrong as soon as an inner bound
		 * carries a NEGATIVE coefficient on an outer dim: for knuth,
		 * z >= y - x + 1 is minimised at x = ubx, while x itself is emitted
		 * just above as x = lbx. The two instantiations then disagree and the
		 * point handed to the Ranking polynomial is outside the domain.
		 *
		 * lexmin fixes each dim before the next is minimised, which is exactly
		 * the point of rank 1 at main_var = m. */
		isl_set *lex = isl_set_lexmin(isl_set_copy(set));
		for (unsigned j = 1; j < inv->nb_var && rc == 0; j++) {
			isl_pw_aff *dim_min = isl_set_dim_min(isl_set_copy(lex), j);
			rc = trahrhe_emit_assign(
				f, depth, isl_set_get_dim_name(set, isl_dim_set, j), dim_min);
			isl_pw_aff_free(dim_min);
		}
		isl_set_free(lex);
	} else {
		/* dim k at its minimum over the dims after it, as a function of the
		 * dims before it */
		for (unsigned k = inv->mode; k < inv->nb_var && rc == 0; k++) {
			isl_set *outer = isl_set_move_dims(isl_set_copy(set), isl_dim_param,
											   nb_param + 1, isl_dim_set, 0, k);
			isl_pw_aff *dim_min = isl_set_dim_min(isl_set_copy(outer), 0);
			rc = trahrhe_emit_assign(
				f, depth, isl_set_get_dim_name(outer, isl_dim_set, 0), dim_min);
			isl_pw_aff_free(dim_min);
			isl_set_free(outer);
		}
	}
	isl_set_free(set);
	return rc;
}

/**
 * @brief <base>_first_rank(m, ...): rank of the first point of the domain where
 * the main variable equals m (what the dichotomic search probes).
 * @param f Stream the code is written to.
 * @param inv The inverted variable.
 * @return 0 on success, -1 on error.
 */
static int emit_first_rank_function(FILE *f, const inverse_t *inv) {
	fprintf(f, "static inline long int %s_first_rank(long int m", inv->base);
	emit_outer_args(f, inv, true);
	fprintf(f, ")\n{\n");

	/* the inner dims */
	if (inv->main + 1 < inv->nb_var) {
		fprintf(f, "\tlong int ");
		trahrhe_emit_names(f, inv->set, isl_dim_set, inv->main + 1,
						   inv->nb_var - inv->main - 1, ", ", "", false);
		fprintf(f, ";\n");
	}

	if (emit_inner_lexmin(f, inv, 1) != 0) {
		return -1;
	}

	fprintf(f, "\treturn ");
	emit_ranking_call(f, inv, "m");
	fprintf(f, ";\n}\n\n");
	return 0;
}

static int emit_dichotomic_function(FILE *f, const inverse_t *inv,
									const char *suffix) {
	const char *x = inv->main_var;
	char *name = trahrhe_asprintf("%s%s", inv->base, suffix);
	emit_pc_function_start(f, inv, name);
	free(name);

	/* the main and inner dims */
	fprintf(f, "\tlong int ");
	trahrhe_emit_names(f, inv->set, isl_dim_set, inv->main,
					   inv->nb_var - inv->main, ", ", "", false);
	fprintf(f, ";\n"
			   "\tlong int upper_bound, fixed_upper_bound;\n"
			   "\tlong int m, rank;\n"
			   "\n");

	/* TODO: the set may contain basic sets where card=infty, which yields
	 * no min or max. Those bsets should be removed from the set using
	 * isl_set_foreach_basic_set */
	if (emit_main_var_bound(f, inv, false, x) != 0) {
		return -1;
	}
	isl_pw_aff *max = main_var_bound(inv, true);
	int rc = trahrhe_emit_assign(f, 1, "upper_bound", max);
	if (rc == 0) {
		rc = trahrhe_emit_assign(f, 1, "fixed_upper_bound", max);
	}
	isl_pw_aff_free(max);
	if (rc != 0) {
		return -1;
	}

	fprintf(f,
			"\n"
			"\twhile (%s + 1 < upper_bound) {\n"
			"\t\tm = (%s + upper_bound) / 2;\n",
			x, x);
	if (emit_inner_lexmin(f, inv, 2) != 0) {
		return -1;
	}
	fprintf(f, "\t\trank = ");
	emit_ranking_call(f, inv, "m");
	fprintf(f,
			";\n"
			"\t\tif (rank <= pc)\n"
			"\t\t\t%s = m;\n"
			"\t\telse\n"
			"\t\t\tupper_bound = m;\n"
			"\t}\n"
			"\tif (%s + 1 == fixed_upper_bound) {\n"
			"\t\tm = %s + 1;\n",
			x, x, x);
	if (emit_inner_lexmin(f, inv, 2) != 0) {
		return -1;
	}
	fprintf(f, "\t\trank = ");
	emit_ranking_call(f, inv, "m");
	fprintf(f,
			";\n"
			"\t\tif (rank <= pc)\n"
			"\t\t\t%s++;\n"
			"\t}\n"
			"\treturn %s;\n"
			"}\n\n",
			x, x);
	return 0;
}

/**
 * @brief C text of a rank bound: the value of the FIRST piece of pwqp. The
 * other pieces are ignored (see TODO.md, 1.).
 * @param pwqp The rank bound.
 * @return The C expression, malloc'd, NULL on error.
 */
char *trahrhe_rank_bound_to_c(__isl_keep isl_pw_qpolynomial *pwqp) {
	trahrhe_c_pieces_t pieces;
	if (trahrhe_pw_qp_to_c_pieces(pwqp, &pieces) != 0) {
		return nullptr;
	}
	char *res = trahrhe_asprintf("%s", pieces.p[0].value);
	trahrhe_c_pieces_clear(&pieces);
	return res;
}

/**
 * @brief C condition equivalent to the parameter set `set` ("1" for the
 * universe)
 * @param set The parameter set.
 * @return The C condition, malloc'd, NULL on error.
 */
char *trahrhe_set_to_c_cond(__isl_keep isl_set *set) {
	char *cond = trahrhe_set_to_c(set);
	if (cond == nullptr || cond[0] != '\0') {
		return cond;
	}
	free(cond);
	return trahrhe_asprintf("1");
}

static int emit_closed_form_function(FILE *f, const inverse_t *inv,
									 const trahrhe_expr_t *expr) {
	char *name = trahrhe_asprintf("%s_closed_form", inv->base);
	emit_pc_function_start(f, inv, name);
	free(name);
	fprintf(f, "\tlong int %s;\n\n", inv->main_var);

	int rc = 0;
	for (size_t i = 0; i < trahrhe_expr_n_piece(expr) && rc == 0; i++) {
		const trahrhe_expr_piece_t *piece = trahrhe_expr_get_piece(expr, i);
		char *rank_min = trahrhe_rank_bound_to_c(piece->rank_min);
		char *rank_max = trahrhe_rank_bound_to_c(piece->rank_max);
		char *domain = trahrhe_set_to_c_cond(piece->domain);
		char *check = trahrhe_set_to_c_cond(piece->check);
		if (rank_min == nullptr || rank_max == nullptr || domain == nullptr ||
			check == nullptr) {
			fprintf(stderr, "Error: Failed to print a trahrhe expression\n");
			rc = -1;
		} else {
			trahrhe_emit_closed_form_piece(f, piece, inv->main_var, rank_min,
										   rank_max, domain, check);
		}
		free(rank_min);
		free(rank_max);
		free(domain);
		free(check);
	}
	if (rc != 0) {
		return -1;
	}

	/* no case applies: let the caller fall back to the dichotomic search */
	fprintf(f, "\treturn TRAHRHE_NO_SOLUTION;\n"
			   "}\n\n");
	return 0;
}

/**
 * @brief Exact inversion (-n). The closed forms (roots of the ranking
 * polynomial, see lib/trahrhe/solver/) are not always right (off-by-one lexmin
 * of a ranking piece, rounding, pieces with no closed form...), so the
 * generated function is:
 *
 *   <f>(pc, ...):
 *       c = <f>_closed_form(pc, ...)
 *       if c is in the bounds of the main variable and
 *          <f>_first_rank(c) <= pc and (c is the last value or
 *          <f>_first_rank(c + 1) > pc)          -- exact integer check
 *           return c
 *       TRAHRHE_FALLBACK("<f>")                 -- hook, no-op by default
 *       return <f>_dichotomy(pc, ...)
 *
 * <f>_first_rank(x) is the rank of the first point where the main variable
 * equals x, i.e. exactly what the dichotomic search probes, so the result is
 * always the one of the dichotomic search.
 * @param f Stream the code is written to.
 * @param inv The inverted variable.
 * @param expr The closed forms.
 * @return 0 on success, -1 on error.
 */
static int emit_checked_closed_form(FILE *f, const inverse_t *inv,
									const trahrhe_expr_t *expr) {
	fprintf(f, "#ifndef TRAHRHE_NO_SOLUTION\n"
			   "#include <limits.h>\n"
			   "/* returned by the closed forms when no case applies */\n"
			   "#define TRAHRHE_NO_SOLUTION LONG_MIN\n"
			   "#endif\n"
			   "#ifndef TRAHRHE_FALLBACK\n"
			   "/* called when a closed form is wrong or missing and the "
			   "dichotomic search\n"
			   " * is used instead; define it before including this header "
			   "to trace it */\n"
			   "#define TRAHRHE_FALLBACK(function_name) ((void)0)\n"
			   "#endif\n\n");

	if (emit_closed_form_function(f, inv, expr) != 0 ||
		emit_dichotomic_function(f, inv, "_dichotomy") != 0 ||
		emit_first_rank_function(f, inv) != 0) {
		return -1;
	}

	const char *name = inv->base;
	emit_pc_function_start(f, inv, name);
	fprintf(f, "\tlong int trahrhe_lb, trahrhe_ub;\n");
	if (emit_main_var_bound(f, inv, false, "trahrhe_lb") != 0 ||
		emit_main_var_bound(f, inv, true, "trahrhe_ub") != 0) {
		return -1;
	}

	fprintf(f, "\tlong int trahrhe_c = %s_closed_form(pc", name);
	emit_outer_args(f, inv, false);
	fprintf(f,
			");\n"
			"\tif (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c "
			"&& trahrhe_c <= trahrhe_ub\n"
			"\t    && %s_first_rank(trahrhe_c",
			name);
	emit_outer_args(f, inv, false);
	fprintf(f,
			") <= pc\n"
			"\t    && (trahrhe_c == trahrhe_ub || %s_first_rank(trahrhe_c + 1",
			name);
	emit_outer_args(f, inv, false);
	fprintf(f,
			") > pc))\n"
			"\t\treturn trahrhe_c;\n"
			"\tTRAHRHE_FALLBACK(\"%s\");\n"
			"\treturn %s_dichotomy(pc",
			name, name);
	emit_outer_args(f, inv, false);
	fprintf(f, ");\n}\n\n");
	return 0;
}

int trahrhe_emit_inverse(FILE *f, __isl_keep isl_set *set,
						 const trahrhe_expr_t *expr, unsigned mode) {
	inverse_t inv;
	if (inverse_init(&inv, set, mode) != 0) {
		return -1;
	}
	int rc = expr != nullptr ? emit_checked_closed_form(f, &inv, expr)
							 : emit_dichotomic_function(f, &inv, "");
	inverse_clear(&inv);
	return rc;
}
