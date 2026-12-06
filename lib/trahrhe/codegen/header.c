/**
 * @file
 * Generated headers (-g) and the printed polynomials and expressions (-p).
 */

#include <stdlib.h>

#include <trahrhe/codegen/codegen.h>
#include <trahrhe/codegen/internal.h>
#include <trahrhe/codegen/isl_c.h>
#include <trahrhe/solver/emit.h>

static void emit_prelude(FILE *f, const trahrhe_expr_list_t *exprs) {
	fprintf(f, "#include <stdio.h>\n"
			   "#include <stdlib.h>\n"
			   "#include <math.h>\n"
			   "#include <complex.h>\n\n"
			   "#ifndef ceild\n"
			   "#define ceild(n, d) (((n) < 0) ? -((-(n)) / (d)) : ((n) + (d) "
			   "- 1) / (d))\n"
			   "#endif\n"
			   "#ifndef floord\n"
			   "#define floord(n, d) (((n) < 0) ? -((-(n) + (d) - 1) / (d)) : "
			   "(n) / (d))\n"
			   "#endif\n"
			   "#ifndef max\n"
			   "#define max(x, y) ((x) > (y) ? (x) : (y))\n"
			   "#endif\n"
			   "#ifndef min\n"
			   "#define min(x, y) ((x) < (y) ? (x) : (y))\n"
			   "#endif\n\n");
	if (trahrhe_expr_list_has_expr(exprs)) {
		trahrhe_emit_closed_form_support(f);
	}
}

int trahrhe_codegen_header(__isl_keep isl_set *set,
						   __isl_keep isl_pw_qpolynomial *ehrhart,
						   __isl_keep isl_pw_qpolynomial *ranking,
						   const trahrhe_expr_list_t *exprs, FILE *f) {
	isl_size nb_var = isl_set_dim(set, isl_dim_set);
	if (nb_var < 0) {
		fprintf(stderr, "Error: Failed to get dimension number\n");
		return -1;
	}
	emit_prelude(f, exprs);

	if (trahrhe_emit_polynomial(f, TRAHRHE_POLY_EHRHART, false, ehrhart, set) !=
			0 ||
		trahrhe_emit_polynomial(f, TRAHRHE_POLY_RANKING, false, ranking, set) !=
			0) {
		return -1;
	}
	for (isl_size i = 0; i < nb_var; i++) {
		if (trahrhe_emit_inverse(f, set,
								 trahrhe_expr_list_get(exprs, (size_t)i),
								 (unsigned)i + 1) != 0) {
			return -1;
		}
	}
	return 0;
}

/**
 * @brief The functions of one tiling level, whose domain is `set`
 * @param f Stream the functions are written to.
 * @param set Domain of the level.
 * @param ehrhart Ehrhart polynomial of the level.
 * @param ranking Ranking polynomial of the level.
 * @param expr Closed forms of the inverted ranking polynomial, NULL for the
 * dichotomic search only.
 * @param nb_prog_param Number of program parameters (the others are the
 * bounds of the enclosing levels).
 * @param with_max Whether to emit <dim0>_Ehrhart_max.
 * @return 0 on success, -1 on error.
 */
static int emit_tiling_level(FILE *f, __isl_keep isl_set *set,
							 __isl_keep isl_pw_qpolynomial *ehrhart,
							 __isl_keep isl_pw_qpolynomial *ranking,
							 const trahrhe_expr_t *expr, int nb_prog_param,
							 bool with_max) {
	if (trahrhe_emit_polynomial(f, TRAHRHE_POLY_EHRHART, true, ehrhart, set) !=
			0 ||
		(with_max &&
		 trahrhe_emit_ehrhart_max(f, ehrhart, set, nb_prog_param) != 0) ||
		trahrhe_emit_polynomial(f, TRAHRHE_POLY_RANKING, true, ranking, set) !=
			0) {
		return -1;
	}
	return trahrhe_emit_inverse(f, set, expr, 0);
}

int trahrhe_codegen_tiling_header(
	__isl_keep isl_set *set, __isl_keep isl_pw_qpolynomial *ehrhart,
	__isl_keep isl_pw_qpolynomial *ranking, isl_set **tiling_set,
	isl_pw_qpolynomial **tiling_ehrhart, isl_pw_qpolynomial **tiling_ranking,
	int tiling_level, const trahrhe_expr_list_t *exprs, FILE *f,
	int gen_header_level) {
	emit_prelude(f, exprs);

	/* the first level (domain of the program) has no enclosing level, so no
	 * Ehrhart_max */
	if (gen_header_level <= 0 &&
		emit_tiling_level(f, set, ehrhart, ranking,
						  trahrhe_expr_list_get(exprs, 0), 0, false) != 0) {
		return -1;
	}
	isl_size nb_prog_param = isl_set_dim(set, isl_dim_param);
	for (int i = 0; i < tiling_level - 1; i++) {
		if (gen_header_level != -1 && gen_header_level != i + 1) {
			continue;
		}
		if (emit_tiling_level(f, tiling_set[i], tiling_ehrhart[i],
							  tiling_ranking[i],
							  trahrhe_expr_list_get(exprs, (size_t)i + 1),
							  nb_prog_param, true) != 0) {
			return -1;
		}
	}
	return 0;
}

int trahrhe_codegen_print_polynomial(FILE *fd,
									 __isl_keep isl_pw_qpolynomial *pwqp,
									 bool ranking) {
	const char *type = ranking ? "Ranking" : "Ehrhart";

	trahrhe_c_pieces_t pieces;
	if (trahrhe_pw_qp_to_isl_pieces(pwqp, &pieces) != 0) {
		fprintf(stderr, "Error: failed to print the %s polynomial\n", type);
		return -1;
	}

	fprintf(fd,
			"==== %s Polynomials ====\n"
			"-----------------------------\n",
			type);

	for (size_t i = 0; i < pieces.n; i++) {
		fprintf(fd,
				"Case no. %zu\n"
				"----------\n"
				"Validity domain :\n"
				"    %s\n"
				"%s Expression :\n"
				"    %s\n\n",
				i,
				pieces.p[i].cond != nullptr ? pieces.p[i].cond : "Whole domain",
				type, pieces.p[i].value);
	}
	trahrhe_c_pieces_clear(&pieces);
	return 0;
}

void trahrhe_codegen_print_expressions(FILE *fd,
									   const trahrhe_expr_list_t *exprs,
									   __isl_keep isl_set *set, int nb_var) {
	for (int i = 0; i < nb_var; i++) {
		fprintf(fd,
				"==== %s Trahrhe expressions ====\n"
				"-------------------------------\n",
				isl_set_get_dim_name(set, isl_dim_set, i));

		const trahrhe_expr_t *expr = trahrhe_expr_list_get(exprs, (size_t)i);
		for (size_t j = 0; j < trahrhe_expr_n_piece(expr); j++) {
			const trahrhe_expr_piece_t *piece = trahrhe_expr_get_piece(expr, j);
			char *domain = isl_set_to_str(piece->domain);
			char *rank_min = isl_pw_qpolynomial_to_str(piece->rank_min);
			char *rank_max = isl_pw_qpolynomial_to_str(piece->rank_max);
			char *check = isl_set_to_str(piece->check);
			char *value = trahrhe_piece_value_str(
				piece, isl_set_get_dim_name(set, isl_dim_set, i));
			fprintf(fd,
					"Case no. %zu\n"
					"----------\n"
					"Validity domain :\n"
					"    %s\n"
					"First rank (rank_min <= pc) :\n"
					"    %s\n"
					"Last rank (pc <= rank_max) :\n"
					"    %s\n"
					"Trahrhe Expression :\n"
					"    %s\n"
					"Valid if :\n"
					"    %s\n\n",
					j, domain, rank_min, rank_max, value, check);
			free(value);
			free(domain);
			free(rank_min);
			free(rank_max);
			free(check);
		}
	}
}
