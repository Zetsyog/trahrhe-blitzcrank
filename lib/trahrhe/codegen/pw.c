/**
 * @file
 * C functions of piecewise objects: Ehrhart and ranking polynomials, the
 * maximum Ehrhart polynomial of a tiling level, and pw_aff assignments.
 *
 * Generated code is indented with one tab per level.
 */

#include <stdlib.h>

#include <isl/ast.h>
#include <isl/space.h>

#include <trahrhe/codegen/internal.h>
#include <trahrhe/codegen/isl_c.h>
#include <trahrhe/util.h>

void trahrhe_emit_names(FILE *f, __isl_keep isl_set *set,
						enum isl_dim_type type, unsigned first, unsigned n,
						const char *sep, const char *prefix, bool lead) {
	for (unsigned i = 0; i < n; i++) {
		fprintf(f, "%s%s%s", (i > 0 || lead) ? sep : "", prefix,
				isl_set_get_dim_name(set, type, first + i));
	}
}

void trahrhe_emit_indent(FILE *f, unsigned depth) {
	for (unsigned i = 0; i < depth; i++) {
		fputc('\t', f);
	}
}

/**
 * @brief "if (cond) return value;" for every piece
 * @param f Stream the statements are written to.
 * @param pieces The pieces, each with a condition.
 */
static void emit_pieces(FILE *f, const trahrhe_c_pieces_t *pieces) {
	for (size_t i = 0; i < pieces->n; i++) {
		fprintf(f,
				"\tif (%s)\n"
				"\t\treturn %s;\n",
				pieces->p[i].cond, pieces->p[i].value);
	}
}

/**
 * @brief End of a function whose pieces do not cover every input: report the
 * input and exit. With `set`, the message lists the arguments (the dims
 * when `with_dims`, then the parameters) and their values.
 * @param f Stream the code is written to.
 * @param name Name of the function, quoted in the message.
 * @param set Domain naming the arguments, NULL for a message without them.
 * @param with_dims Whether the dims of `set` are arguments.
 */
static void emit_no_domain(FILE *f, const char *name, __isl_keep isl_set *set,
						   bool with_dims) {
	if (set == nullptr) {
		fprintf(f,
				"\tfprintf(stderr, \"Error %s: no corresponding domain\\n\");\n"
				"\texit(1);\n"
				"}\n\n",
				name);
		return;
	}
	unsigned nb_var = with_dims ? isl_set_dim(set, isl_dim_set) : 0;
	unsigned nb_param = isl_set_dim(set, isl_dim_param);

	fprintf(f, "\tfprintf(stderr, \"Error %s: no corresponding domain: (",
			name);
	trahrhe_emit_names(f, set, isl_dim_set, 0, nb_var, ", ", "", false);
	trahrhe_emit_names(f, set, isl_dim_param, 0, nb_param, ", ", "",
					   nb_var > 0);
	fprintf(f, ") = (");
	for (unsigned i = 0; i < nb_var + nb_param; i++) {
		fprintf(f, "%s%%ld", i > 0 ? ", " : "");
	}
	fprintf(f, ")\\n\"");
	trahrhe_emit_names(f, set, isl_dim_set, 0, nb_var, ", ", "", true);
	trahrhe_emit_names(f, set, isl_dim_param, 0, nb_param, ", ", "", true);
	fprintf(f, ");\n"
			   "\texit(1);\n"
			   "}\n\n");
}

int trahrhe_emit_polynomial(FILE *f, trahrhe_poly_kind_t kind, bool tiling,
							__isl_keep isl_pw_qpolynomial *pwqp,
							__isl_keep isl_set *set) {
	const char *base = kind == TRAHRHE_POLY_EHRHART ? "Ehrhart" : "Ranking";
	isl_size nb_var = isl_set_dim(set, isl_dim_set);
	isl_size nb_param = isl_set_dim(set, isl_dim_param);
	const char *dim0 = isl_set_get_dim_name(set, isl_dim_set, 0);
	if (nb_var < 0 || nb_param < 0 || dim0 == nullptr) {
		fprintf(stderr, "Error: Failed to get the dimensions of the domain\n");
		return -1;
	}
	trahrhe_c_pieces_t pieces;
	if (trahrhe_pw_qp_to_c_pieces(pwqp, &pieces) != 0) {
		fprintf(stderr, "Error: Failed to print the %s polynomial\n", base);
		return -1;
	}
	char *name = tiling ? trahrhe_asprintf("%s_%s", dim0, base)
						: trahrhe_asprintf("%s", base);

	fprintf(f,
			"/******************************** %s Polynomials "
			"********************************/\n"
			"static inline long int %s(",
			name, name);
	if (kind == TRAHRHE_POLY_RANKING) {
		trahrhe_emit_names(f, set, isl_dim_set, 0, nb_var, ", ", "long int ",
						   false);
	}
	trahrhe_emit_names(f, set, isl_dim_param, 0, nb_param, ", ", "long int ",
					   kind == TRAHRHE_POLY_RANKING);
	fprintf(f, ")\n{\n");

	if (pieces.p[0].cond == nullptr) {
		fprintf(f, "\treturn %s;\n}\n\n", pieces.p[0].value);
	} else {
		emit_pieces(f, &pieces);
		emit_no_domain(f, name, set, kind == TRAHRHE_POLY_RANKING);
	}

	trahrhe_c_pieces_clear(&pieces);
	free(name);
	return 0;
}

/**
 * @brief The tiling Ehrhart polynomial (params [prog..., lb0, ub0, lb1, ub1,
 * ...]) restricted to width-1 bands: lb<d> and ub<d> become the domain [lb0,
 * ub0, lb1, ub1, ...] (parameters [prog...]), restricted to ub<d> = lb<d>.
 * ub<d> cannot be substituted away: isl only substitutes in quasi-polynomials
 * without integer divisions.
 * @param ehrhart The tiling Ehrhart polynomial.
 * @param nb_prog_param Number of program parameters.
 * @param nb_pairs Number of lb/ub pairs after them.
 * @return The restricted polynomial, NULL on error.
 */
static __isl_give isl_pw_qpolynomial *
width_one_band_volume(__isl_keep isl_pw_qpolynomial *ehrhart, int nb_prog_param,
					  int nb_pairs) {
	isl_pw_qpolynomial *pw = isl_pw_qpolynomial_move_dims(
		isl_pw_qpolynomial_copy(ehrhart), isl_dim_in, 0, isl_dim_param,
		nb_prog_param, 2 * nb_pairs);
	isl_set *bands = isl_set_universe(isl_pw_qpolynomial_get_domain_space(pw));
	for (int i = 0; i < nb_pairs; i++) {
		bands =
			isl_set_equate(bands, isl_dim_set, 2 * i, isl_dim_set, 2 * i + 1);
	}
	return isl_pw_qpolynomial_intersect_domain(pw, bands);
}

/**
 * @brief <dim>_Ehrhart(..., lb<d>, ub<d>, ...) is the volume of the bands
 * [lb<d>, ub<d>] of the enclosing levels. With lb<d> == ub<d> == x it is the
 * volume of a single column; its maximum over x (barvinok's `ub`, i.e.
 * isl_pw_qpolynomial_bound with isl_fold_max) is the largest column volume,
 * a quasi-polynomial in the program parameters.
 *
 * The params of `set` are [prog params ..., lb<d0>, ub<d0>, lb<d1>, ...]:
 * one lb/ub pair per enclosing tiling level (math.c adds them after the
 * nb_prog_param program parameters). Level 1 has none.
 * @param f Stream the function is written to.
 * @param ehrhart Ehrhart polynomial of the tiling level.
 * @param set Domain of the tiling level.
 * @param nb_prog_param Number of program parameters of `set`.
 * @return 0 on success, -1 on error.
 */
int trahrhe_emit_ehrhart_max(FILE *f, __isl_keep isl_pw_qpolynomial *ehrhart,
							 __isl_keep isl_set *set, int nb_prog_param) {
	const char *dim0 = isl_set_get_dim_name(set, isl_dim_set, 0);
	isl_size nb_param = isl_set_dim(set, isl_dim_param);
	if (dim0 == nullptr || nb_param < 0) {
		fprintf(stderr, "Error: Failed to get the dimensions of the domain\n");
		return -1;
	}
	const int nb_pairs = (nb_param - nb_prog_param) / 2;
	char *name = trahrhe_asprintf("%s_Ehrhart_max", dim0);

	isl_bool tight;
	isl_pw_qpolynomial_fold *fold = isl_pw_qpolynomial_bound(
		width_one_band_volume(ehrhart, nb_prog_param, nb_pairs), isl_fold_max,
		&tight);
	trahrhe_c_pieces_t pieces;
	int rc = trahrhe_pw_fold_to_c_pieces(fold, &pieces);
	isl_pw_qpolynomial_fold_free(fold);
	if (rc != 0) {
		fprintf(stderr, "Error %s: failed to bound the Ehrhart polynomial\n",
				name);
		free(name);
		return -1;
	}

	fprintf(f,
			"/**************** %s : max Ehrhart over width-1 bands "
			"(%s) ****************/\n"
			"static inline long int %s(",
			name,
			nb_pairs > 0 ? "lb == ub at every enclosing level"
						 : "no enclosing level",
			name);
	if (nb_prog_param > 0) {
		trahrhe_emit_names(f, set, isl_dim_param, 0, nb_prog_param, ", ",
						   "long int ", false);
	} else {
		fprintf(f, "void");
	}
	fprintf(f, ")\n{\n");

	if (pieces.p[0].cond == nullptr) {
		fprintf(f, "\treturn %s;\n}\n\n", pieces.p[0].value);
	} else {
		emit_pieces(f, &pieces);
		emit_no_domain(f, name, nullptr, false);
	}

	trahrhe_c_pieces_clear(&pieces);
	free(name);
	return 0;
}

static bool is_select(__isl_keep isl_ast_expr *expr) {
	if (isl_ast_expr_get_type(expr) != isl_ast_expr_op) {
		return false;
	}
	enum isl_ast_expr_op_type op = isl_ast_expr_op_get_type(expr);
	return op == isl_ast_expr_op_select || op == isl_ast_expr_op_cond;
}

/**
 * @brief The chain of selects "c1 ? a1 : c2 ? a2 : ... : z" that isl builds for
 * pa becomes an if / else if / else chain. isl prints the operands of a select
 * without parentheses, so each operand printed alone has the text of the inline
 * expression. Any other operand (even one containing a select) is printed
 * whole.
 * @param f Stream the statements are written to.
 * @param depth Indentation, in tabs.
 * @param var Name of the assigned variable.
 * @param pa The assigned value.
 * @return 0 on success, -1 on error.
 */
int trahrhe_emit_assign(FILE *f, unsigned depth, const char *var,
						__isl_keep isl_pw_aff *pa) {
	isl_ast_expr *expr = trahrhe_pw_aff_to_ast(pa);
	if (expr == nullptr) {
		fprintf(stderr, "Error: failed to build the C expression of %s\n", var);
		return -1;
	}

	int rc = 0;
	size_t nb_if = 0;
	while (rc == 0 && is_select(expr)) {
		isl_ast_expr *cond = isl_ast_expr_op_get_arg(expr, 0);
		isl_ast_expr *value = isl_ast_expr_op_get_arg(expr, 1);
		isl_ast_expr *other = isl_ast_expr_op_get_arg(expr, 2);
		char *cond_str = isl_ast_expr_to_C_str(cond);
		char *value_str = isl_ast_expr_to_C_str(value);
		if (cond_str == nullptr || value_str == nullptr) {
			rc = -1;
		} else {
			if (nb_if == 0) {
				trahrhe_emit_indent(f, depth);
				fprintf(f, "if (%s) {\n", cond_str);
			} else {
				fprintf(f, " else if (%s) {\n", cond_str);
			}
			trahrhe_emit_indent(f, depth + 1);
			fprintf(f, "%s = %s;\n", var, value_str);
			trahrhe_emit_indent(f, depth);
			fprintf(f, "}");
		}
		free(cond_str);
		free(value_str);
		isl_ast_expr_free(cond);
		isl_ast_expr_free(value);
		isl_ast_expr_free(expr);
		expr = other;
		nb_if++;
	}

	char *last = rc == 0 ? isl_ast_expr_to_C_str(expr) : nullptr;
	isl_ast_expr_free(expr);
	if (last == nullptr) {
		return -1;
	}
	if (nb_if == 0) {
		trahrhe_emit_indent(f, depth);
		fprintf(f, "%s = %s;\n", var, last);
	} else {
		fprintf(f, " else {\n");
		trahrhe_emit_indent(f, depth + 1);
		fprintf(f, "%s = %s;\n", var, last);
		trahrhe_emit_indent(f, depth);
		fprintf(f, "}\n");
	}
	free(last);
	return 0;
}
