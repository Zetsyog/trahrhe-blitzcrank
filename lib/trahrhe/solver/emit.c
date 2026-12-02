#include <stdio.h>
#include <stdlib.h>

#include <trahrhe/expr.h>
#include <trahrhe/solver/emit.h>
#include <trahrhe/util.h>

void trahrhe_emit_closed_form_support(FILE *f) {
	fputs(trahrhe_real_roots_text, f);
	fputc('\n', f);
}

static void trahrhe_emit_constant_piece(FILE *f,
										const trahrhe_expr_piece_t *piece,
										const char *main_var,
										const char *check) {
	fprintf(f,
			"\t\t%s = %s;\n"
			"\t\tif (%s)\n"
			"\t\t\treturn %s;\n",
			main_var, piece->value, check, main_var);
}

static void trahrhe_emit_polynomial_piece(FILE *f,
										  const trahrhe_expr_piece_t *piece,
										  const char *main_var,
										  const char *check) {
	fprintf(f, "\t\tconst long double trahrhe_p[%d] = {\n", piece->degree + 1);
	for (int k = 0; k <= piece->degree; k++) {
		fprintf(f, "\t\t\t%s(%s)%s\n", k == 0 ? "-(long double)pc + " : "",
				piece->coeffs[k], k < piece->degree ? "," : "");
	}
	fprintf(f,
			"\t\t};\n"
			"\t\tlong double trahrhe_x[TRAHRHE_MAX_DEGREE];\n"
			"\t\tint trahrhe_n = trahrhe_real_roots(%d, trahrhe_p, "
			"trahrhe_x);\n"
			"\t\tfor (int trahrhe_k = 0; trahrhe_k < trahrhe_n; "
			"trahrhe_k++) {\n"
			"\t\t\tif (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))\n"
			"\t\t\t\tcontinue;\n"
			"\t\t\t%s = (long int)trahrhe_root_floor(%d, trahrhe_p, "
			"trahrhe_x[trahrhe_k]);\n"
			"\t\t\tif (%s)\n"
			"\t\t\t\treturn %s;\n"
			"\t\t}\n",
			piece->degree, main_var, piece->degree, check, main_var);
}

void trahrhe_emit_closed_form_piece(FILE *f, const trahrhe_expr_piece_t *piece,
									const char *main_var, const char *rank_min,
									const char *rank_max, const char *domain,
									const char *check) {
	fprintf(f, "\tif (%s <= pc && pc <= %s && (%s)) {\n", rank_min, rank_max,
			domain);
	if (piece->value != nullptr) {
		trahrhe_emit_constant_piece(f, piece, main_var, check);
	} else {
		trahrhe_emit_polynomial_piece(f, piece, main_var, check);
	}
	fprintf(f, "\t}\n");
}

char *trahrhe_piece_value_str(const trahrhe_expr_piece_t *piece,
							  const char *main_var) {
	if (piece->value != nullptr) {
		return trahrhe_asprintf("%s", piece->value);
	}
	char *poly = trahrhe_asprintf("(%s)", piece->coeffs[0]);
	for (int k = 1; k <= piece->degree; k++) {
		char *term =
			k == 1
				? trahrhe_asprintf("(%s)*%s", piece->coeffs[k], main_var)
				: trahrhe_asprintf("(%s)*%s^%d", piece->coeffs[k], main_var, k);
		char *next = trahrhe_asprintf("%s + %s", poly, term);
		free(poly);
		free(term);
		poly = next;
	}
	char *res = trahrhe_asprintf("%s such that %s = pc", main_var, poly);
	free(poly);
	return res;
}
