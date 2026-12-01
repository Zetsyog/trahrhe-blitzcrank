#include "trahrhe/util.h"
#if (defined(__cplusplus) && __cplusplus >= 201103L)
#include <cstddef>
/* C2x/C23 or later? */
#elif (defined(__STDC__) && defined(__STDC_VERSION__) &&                       \
	   (__STDC_VERSION__ >= 202300L))
#include <stddef.h> /* nullptr_t */
/* pre C23, pre C++11 or non-standard */
#else
#ifndef nullptr
#define nullptr NULL
#endif // nullptr
#endif // __STDC_VERSION__

#include <ctype.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <isl/aff.h>
#include <isl/aff_type.h>
#include <isl/constraint.h>
#include <isl/ctx.h>
#include <isl/local_space.h>
#include <isl/map_type.h>
#include <isl/polynomial.h>
#include <isl/polynomial_type.h>
#include <isl/printer.h>
#include <isl/printer_type.h>
#include <isl/set.h>
#include <isl/space_type.h>

#include <trahrhe/internal.h>
#include <trahrhe/legacy/codegen.h>
#include <trahrhe/legacy/math.h>
#include <trahrhe/legacy/maxima2cfloat/lexer.h>
#include <trahrhe/legacy/maxima2cfloat/parser.h>

#define STR_EXPAND(tok) #tok
#define STR(tok) STR_EXPAND(tok)

// Convert an isl_pw_qpolynomial into a string C function, function_type is 1
// when Ehrhart and 2 when ranking
int isl_pw_qpolynomial_to_c_function_str(
	isl_pw_qpolynomial *input_pw_qpolynomial, isl_set *input_set,
	int function_type, FILE *input_header_file) {
	isl_ctx *printer_ctx = isl_pw_qpolynomial_get_ctx(input_pw_qpolynomial);

	isl_printer *p = isl_printer_to_str(printer_ctx);

	p = isl_printer_set_output_format(p, ISL_FORMAT_C);

	const char *dim_name = isl_set_get_dim_name(input_set, isl_dim_out, 0);
	if (dim_name == nullptr) {
		fprintf(stderr, "Error: Failed to get dimension name\n");
		isl_printer_free(p);
		return -1;
	}
	size_t function_name_len =
		strlen(dim_name) + 16; // is an arbitrary size that is superior to
							   // "Ehrhart" or "Ranking" so it should be ok
	char *function_name = calloc(function_name_len, sizeof(char));
	if (function_name == nullptr) {
		fprintf(stderr, "Error: Failed to allocate memory for function name\n");
		exit(EXIT_FAILURE);
	}

	if (function_type == TRAHRHE_FUN_TYPE_EHRHART) {
		snprintf(function_name, function_name_len, "Ehrhart");
	}
	if (function_type == TRAHRHE_FUN_TYPE_RANKING) {
		snprintf(function_name, function_name_len, "Ranking");
	}
	if (function_type == TRAHRHE_FUN_TYPE_TILING_EHRHART) {
		snprintf(function_name, function_name_len, "%s_Ehrhart", dim_name);
	}
	if (function_type == TRAHRHE_FUN_TYPE_TILING_RANKING) {
		snprintf(function_name, function_name_len, "%s_Ranking", dim_name);
	}

	int nb_case = isl_pw_qpolynomial_n_piece(input_pw_qpolynomial);

	fprintf(input_header_file,
			"/******************************** %s Polynomials "
			"********************************/\n"
			"static inline long int %s(",
			function_name, function_name);

	int nb_var = isl_set_dim(input_set, isl_dim_out);
	int nb_param = isl_set_dim(input_set, isl_dim_param);

	if (function_type == TRAHRHE_FUN_TYPE_RANKING ||
		function_type == TRAHRHE_FUN_TYPE_TILING_RANKING) {
		if (nb_var > 0) {
			for (int i = 0; i < nb_var - 1; i++) {
				fprintf(input_header_file, "long int %s,",
						isl_set_get_dim_name(input_set, isl_dim_out, i));
			}
			fprintf(input_header_file, "long int %s",
					isl_set_get_dim_name(input_set, isl_dim_out, nb_var - 1));
		}
	}

	if (function_type == TRAHRHE_FUN_TYPE_EHRHART ||
		function_type == TRAHRHE_FUN_TYPE_TILING_EHRHART) {
		if (nb_param > 0) {
			for (int i = 0; i < nb_param - 1; i++) {
				fprintf(input_header_file, "long int %s,",
						isl_set_get_dim_name(input_set, isl_dim_param, i));
			}
			fprintf(
				input_header_file, "long int %s",
				isl_set_get_dim_name(input_set, isl_dim_param, nb_param - 1));
		}
	} else {
		if (nb_param > 0) {
			for (int i = 0; i < nb_param; i++) {
				fprintf(input_header_file, ",long int %s",
						isl_set_get_dim_name(input_set, isl_dim_param, i));
			}
		}
	}
	fprintf(input_header_file, ")\n{\n");

	// Copy the input string to a modifiable buffer
	p = isl_printer_flush(p);
	p = isl_printer_print_pw_qpolynomial(p, input_pw_qpolynomial);
	char *str_pw_qpolynomial_input = isl_printer_get_str(p);
	p = isl_printer_flush(p);

	char *start_expr;
	char *start_cond;
	char *context = nullptr; // For strtok_r
	char *token;
	char *token_ctx = nullptr;

	token = strtok_r(str_pw_qpolynomial_input, ":", &context);

	if (!strchr(token, '?')) {
		fprintf(input_header_file,
				"    return %s;\n"
				"}\n",
				token);
		goto _isl_pw_qpolynomial_to_c_fun_exit;
	} else {
		// Loop through the polynomials
		for (int i = 0; i < nb_case; i++) {
			// Split the token into expression and condition based on '?'
			start_cond = strtok_r(token, "?", &token_ctx);
			start_expr = strtok_r(nullptr, "?", &token_ctx);

			// Trim spaces
			while (*start_expr == ' ')
				start_expr++;
			while (*start_cond == ' ')
				start_cond++;

			fprintf(input_header_file,
					"    if(%s)\n"
					"    {\n"
					"        return %s;\n"
					"    }\n",
					start_cond, start_expr);

			// Get the next token for the loop
			token = strtok_r(nullptr, ":", &context);
		}
	}

	fprintf(input_header_file,
			"    fprintf(stderr,\"Error %s: no corresponding domain: (",
			function_name);

	if (function_type == 1 || function_type == 3) {
		if (nb_var > 0) {
			for (int i = 0; i < nb_var - 1; i++) {
				fprintf(input_header_file, "%s,",
						isl_set_get_dim_name(input_set, isl_dim_out, i));
			}
			fprintf(input_header_file, "%s",
					isl_set_get_dim_name(input_set, isl_dim_out, nb_var - 1));
		}
	}
	if (nb_param > 0) {
		for (int i = 0; i < nb_param; i++) {
			fprintf(input_header_file, ",%s",
					isl_set_get_dim_name(input_set, isl_dim_param, i));
		}
	}

	fprintf(input_header_file, ") = (");

	if (function_type == 1 || function_type == 3) {
		if (nb_var > 0) {
			for (int i = 0; i < nb_var - 1; i++) {
				fprintf(input_header_file, "%%ld,");
			}
			fprintf(input_header_file, "%%ld");
		}
	}
	if (nb_param > 0) {
		for (int i = 0; i < nb_param; i++) {
			fprintf(input_header_file, ",%%ld");
		}
	}

	fprintf(input_header_file, ")\\n\"");

	if (function_type == 1 || function_type == 3) {
		if (nb_var > 0) {
			for (int i = 0; i < nb_var; i++) {
				fprintf(input_header_file, ",%s",
						isl_set_get_dim_name(input_set, isl_dim_out, i));
			}
		}
	}
	if (nb_param > 0) {
		for (int i = 0; i < nb_param; i++) {
			fprintf(input_header_file, ",%s",
					isl_set_get_dim_name(input_set, isl_dim_param, i));
		}
	}

	fprintf(input_header_file,
			");\n"
			"    exit(1);\n"
			"}  /* end %s */\n\n",
			function_name);
_isl_pw_qpolynomial_to_c_fun_exit:
	free(str_pw_qpolynomial_input);
	free(function_name);

	isl_printer_free(p);
	return 0;
}

// ============================================================================
// Generate a C function returning the MAXIMUM of a tiling Ehrhart polynomial
// over all width-1 bands (lb<dim> == ub<dim>).
//
// <dim>_Ehrhart(lb<dim>, ub<dim>) is the volume of the band [lb<dim>, ub<dim>].
// Setting lb<dim> == ub<dim> == x reduces it to the volume of the single column
// x; maximizing over x (barvinok's `ub`, i.e. isl_pw_qpolynomial_bound with
// isl_fold_max) yields the largest column volume, as a quasi-polynomial in the
// remaining program parameters.
//
// Generated function: "<dim>_Ehrhart_max(<program params>)".
//
// input_pw_qpolynomial : the tiling Ehrhart pw_qpolynomial
// input_set            : matching tiling set; its params are
//                        [prog params ..., lb<d0>, ub<d0>, lb<d1>, ub<d1>, ...]
// nb_prog_param        : number of ORIGINAL program params (preceding lb/ub)
// ============================================================================
int isl_pw_qpolynomial_max_to_c_function_str(
	__isl_keep isl_pw_qpolynomial *input_pw_qpolynomial,
	__isl_keep isl_set *input_set, int nb_prog_param, FILE *input_header_file) {

	isl_ctx *ctx = isl_pw_qpolynomial_get_ctx(input_pw_qpolynomial);

	const char *dim_name = isl_set_get_dim_name(input_set, isl_dim_out, 0);
	if (dim_name == nullptr) {
		fprintf(stderr, "Error: Failed to get dimension name\n");
		return -1;
	}

	size_t function_name_len = strlen(dim_name) + 20;
	char *function_name = calloc(function_name_len, sizeof(char));
	if (function_name == nullptr) {
		fprintf(stderr, "Error: Failed to allocate memory for function name\n");
		exit(EXIT_FAILURE);
	}
	snprintf(function_name, function_name_len, "%s_Ehrhart_max", dim_name);

	// One lb/ub pair per enclosing tiling level (math.c adds them at
	// nb_prog_param + 2i and +1). Level 1 has none: the polynomial is already a
	// function of the program parameters, and there is nothing to maximise over.
	const int nb_param = isl_set_dim(input_set, isl_dim_param);
	const int nb_pairs = (nb_param - nb_prog_param) / 2;

	const char **lb_names = calloc(nb_pairs ? nb_pairs : 1, sizeof(char *));
	const char **ub_names = calloc(nb_pairs ? nb_pairs : 1, sizeof(char *));
	for (int i = 0; i < nb_pairs; i++) {
		lb_names[i] = isl_set_get_dim_name(input_set, isl_dim_param, nb_prog_param + 2 * i);
		ub_names[i] = isl_set_get_dim_name(input_set, isl_dim_param, nb_prog_param + 2 * i + 1);
	}

	// --- 1. Sérialiser le pw_qpolynomial ------------------------------------
	//   format : "[p..., lb<d>, ub<d>] -> { expr : cond; expr : cond }"
	char *src = isl_pw_qpolynomial_to_str(input_pw_qpolynomial);

	// Corps : tout ce qui suit la première '{' (accolade fermante incluse)
	char *brace = strchr(src, '{');
	if (brace == nullptr) {
		fprintf(stderr, "Error %s: unexpected pw_qpolynomial format\n",
				function_name);
		free(src);
		free(function_name);
		free(lb_names);
		free(ub_names);
		return -1;
	}
	char *body = brace + 1;

	// --- 2. Substituer ub<d> -> lb<d> (bande de largeur 1) -------------------
	//   lb_name et ub_name ont la MEME longueur ("lb"+d / "ub"+d) : on peut
	//   réécrire sur place. On vérifie qu'il s'agit bien d'un token entier.
	for (int i = 0; i < nb_pairs; i++) {
		size_t nlen = strlen(ub_names[i]);
		for (char *q = body; (q = strstr(q, ub_names[i])) != nullptr; q += nlen) {
			/* isl writes coefficients glued to the parameter ("32ub..."), so a
			 * digit run is a boundary unless it is itself the tail of an
			 * identifier. */
			const char *p = q;
			while (p > body && isdigit((unsigned char)*(p - 1)))
				p--;
			char before = (p == body) ? ' ' : *(p - 1);
			char after = *(q + nlen);
			if (isalpha((unsigned char)before) || before == '_' ||
				isalnum((unsigned char)after) || after == '_')
				continue;
			memcpy(q, lb_names[i], nlen);
		}
	}

	// --- 3. Reconstruire : lb<d> devient une dimension de DOMAINE ------------
	//   ISL exige que CHAQUE morceau répète le tuple : "[lb] -> expr : cond"
	int nb_piece = isl_pw_qpolynomial_n_piece(input_pw_qpolynomial);

	// Each piece now repeats the whole tuple, so every lb name counts once per
	// piece, plus its separator.
	size_t cap = strlen(body) + 128;
	for (int i = 0; i < nb_pairs; i++)
		cap += (size_t)nb_piece * (strlen(lb_names[i]) + 4);
	cap += (size_t)nb_piece * 8;   // les "[", "] -> " et "; " de chaque morceau
	for (int i = 0; i < nb_prog_param; i++)
		cap += strlen(isl_set_get_dim_name(input_set, isl_dim_param, i)) + 4;

	char *newstr = calloc(cap, sizeof(char));
	if (newstr == nullptr) {
		fprintf(stderr, "Error: allocation failed\n");
		exit(EXIT_FAILURE);
	}

	// Retirer l'accolade fermante finale du corps
	char *end = strrchr(body, '}');
	if (end != nullptr)
		*end = '\0';

	// Liste des paramètres du programme (lb/ub disparaissent)
	if (nb_prog_param > 0) {
		trahrhe_safe_strcat(newstr, "[", cap);
		for (int i = 0; i < nb_prog_param; i++) {
			if (i > 0)
				trahrhe_safe_strcat(newstr, ", ", cap);
			trahrhe_safe_strcat(
				newstr, isl_set_get_dim_name(input_set, isl_dim_param, i), cap);
		}
		trahrhe_safe_strcat(newstr, "] -> ", cap);
	}

	trahrhe_safe_strcat(newstr, "{ ", cap);

	char *saveptr = nullptr;
	char *piece = strtok_r(body, ";", &saveptr);
	int first = 1;
	while (piece != nullptr) {
		if (!first) {
			trahrhe_safe_strcat(newstr, "; ", cap);
		}
		trahrhe_safe_strcat(newstr, "[", cap);
		for (int i = 0; i < nb_pairs; i++) {
			if (i > 0)
				trahrhe_safe_strcat(newstr, ", ", cap);
			trahrhe_safe_strcat(newstr, lb_names[i], cap);
		}
		trahrhe_safe_strcat(newstr, "] -> ", cap);
		while (*piece == ' ')
			piece++;
		trahrhe_safe_strcat(newstr, piece, cap);
		first = 0;
		piece = strtok_r(nullptr, ";", &saveptr);
	}

	trahrhe_safe_strcat(newstr, " }", cap);

	isl_pw_qpolynomial *pwqp = isl_pw_qpolynomial_read_from_str(ctx, newstr);
	if (pwqp == nullptr) {
		fprintf(stderr, "Error %s: failed to parse:\n%s\n", function_name,
				newstr);
		free(src);
		free(newstr);
		free(function_name);
		free(lb_names);
		free(ub_names);
		return -1;
	}

	// --- 4. `ub` de barvinok : max sur la dimension de domaine lb<d> ---------
	isl_bool tight;
	isl_pw_qpolynomial_fold *fold =
		isl_pw_qpolynomial_bound(pwqp, isl_fold_max, &tight);

	free(src);
	free(newstr);

	// --- 5. Emit the C function ---------------------------------------------
	isl_printer *p = isl_printer_to_str(ctx);
	p = isl_printer_set_output_format(p, ISL_FORMAT_C);

	fprintf(input_header_file,
			"/**************** %s : max Ehrhart over width-1 bands "
			"(%s) ****************/\n"
			"static inline long int %s(",
			function_name,
			nb_pairs > 0 ? "lb == ub at every enclosing level" : "no enclosing level",
			function_name);

	if (nb_prog_param > 0) {
		for (int i = 0; i < nb_prog_param; i++) {
			fprintf(input_header_file, "%slong int %s", (i == 0) ? "" : ",",
					isl_set_get_dim_name(input_set, isl_dim_param, i));
		}
	} else {
		fprintf(input_header_file, "void");
	}
	fprintf(input_header_file, ")\n{\n");

	p = isl_printer_flush(p);
	p = isl_printer_print_pw_qpolynomial_fold(p, fold);
	char *str_fold = isl_printer_get_str(p);
	p = isl_printer_flush(p);

	int nb_case = isl_pw_qpolynomial_fold_n_piece(fold);

	char *context = nullptr;
	char *token_ctx = nullptr;
	char *token = strtok_r(str_fold, ":", &context);

	if (token != nullptr && !strchr(token, '?')) {
		fprintf(input_header_file, "    return %s;\n}  /* end %s */\n\n", token,
				function_name);
	} else {
		for (int i = 0; i < nb_case && token != nullptr; i++) {
			char *start_cond = strtok_r(token, "?", &token_ctx);
			char *start_expr = strtok_r(nullptr, "?", &token_ctx);
			if (start_cond == nullptr || start_expr == nullptr)
				break;
			while (*start_expr == ' ')
				start_expr++;
			while (*start_cond == ' ')
				start_cond++;

			fprintf(input_header_file,
					"    if(%s)\n"
					"    {\n"
					"        return %s;\n"
					"    }\n",
					start_cond, start_expr);

			token = strtok_r(nullptr, ":", &context);
		}

		fprintf(
			input_header_file,
			"    fprintf(stderr,\"Error %s: no corresponding domain\\n\");\n"
			"    exit(1);\n"
			"}  /* end %s */\n\n",
			function_name, function_name);
	}

	free(str_fold);
	free(function_name);
	free(lb_names);
	free(ub_names);
	isl_printer_free(p);
	isl_pw_qpolynomial_fold_free(fold);

	return 0;
}

int isl_pw_aff_to_c_if_statement(__isl_keep isl_pw_aff *input_pw_aff,
								 FILE *input_header_file,
								 const char *var_name) {
	isl_ctx *printer_ctx = isl_pw_aff_get_ctx(input_pw_aff);

	isl_printer *p = isl_printer_to_str(printer_ctx);

	p = isl_printer_set_output_format(p, ISL_FORMAT_C);

	int nb_case = isl_pw_aff_n_piece(input_pw_aff);

	p = isl_printer_print_pw_aff(p, input_pw_aff);

	// Copy the input string to a modifiable buffer
	char *str_isl_pw_aff = isl_printer_get_str(p);
	p = isl_printer_flush(p);

	char *start_expr;
	char *start_cond;
	char *context = nullptr; // For strtok_r
	char *token;

	token = strtok_r(str_isl_pw_aff, ":", &context);

	if (!strchr(token, '?')) {
		fprintf(input_header_file, "    %s = %s;\n", var_name, token);
	} else {
		// Loop through the polynomials
		for (int i = 0; i < nb_case; i++) {
			// printf("token --> %s\n", token);
			// Split the token into expression and condition based on '?'
			start_cond = strtok_r(token, "?", &token);
			// printf("start_cond --> %s\n\n", start_cond);
			start_expr = strtok_r(nullptr, "?", &token);
			// printf("start_expr --> %s\n\n", start_expr);

			// Trim spaces
			// while (*start_expr == ' ') start_expr++;
			// while (*start_cond == ' ') start_cond++;

			if (!start_expr) {
				fprintf(input_header_file, "        %s = %s;\n", var_name,
						start_cond);
				for (int j = 0; j < i; j++) {
					fprintf(input_header_file, "}");
				}
				fprintf(input_header_file, "\n");

				free(str_isl_pw_aff);
				isl_printer_free(p);
				return 0;
			}

			fprintf(input_header_file,
					"    if(%s){\n"
					"        %s = %s;\n"
					"    }else{\n",
					start_cond, var_name, start_expr);

			// Get the next token for the loop
			token = strtok_r(nullptr, ":", &context);
		}
	}

	free(str_isl_pw_aff);

	isl_printer_free(p);
	return 0;
}

/* Names of the functions generated for the main variable of `mode`
 * (mode 0: tiling level, main variable is dim 0; mode > 0: no tiling, main
 * variable is dim mode - 1). */
static void trahrhe_function_names(isl_set *input_set, unsigned mode,
								   const char *suffix, char **function_name,
								   char **ranking_function_name) {
	const char *main_var =
		isl_set_get_dim_name(input_set, isl_dim_out, mode == 0 ? 0 : mode - 1);
	if (mode == 0) {
		*function_name =
			trahrhe_asprintf("%s_trahrhe_%s%s", main_var, main_var, suffix);
		*ranking_function_name = trahrhe_asprintf("%s_Ranking", main_var);
	} else {
		*function_name = trahrhe_asprintf("trahrhe_%s%s", main_var, suffix);
		*ranking_function_name = trahrhe_asprintf("Ranking");
	}
}

/* Print the arguments following `pc` in a trahrhe function: the enclosing
 * dimensions (non tiling mode) then the parameters, each prefixed by
 * ",long int " when `typed`, by ", " otherwise. */
static void trahrhe_print_outer_args(isl_set *input_set, unsigned mode,
									 bool typed, FILE *file) {
	const char *sep = typed ? ",long int " : ", ";
	if (mode > 1) {
		for (size_t i = 0; i < mode - 1; i++) {
			fprintf(file, "%s%s", sep,
					isl_set_get_dim_name(input_set, isl_dim_out, i));
		}
	}
	isl_size nb_param = isl_set_dim(input_set, isl_dim_param);
	for (isl_size i = 0; i < nb_param; i++) {
		fprintf(file, "%s%s", sep,
				isl_set_get_dim_name(input_set, isl_dim_param, i));
	}
}

/* Min (or max) of the main variable, as a function of the parameters and,
 * in non tiling mode, of the enclosing dimensions */
static __isl_give isl_pw_aff *trahrhe_main_var_bound(isl_set *input_set,
													 unsigned mode, bool max) {
	if (mode == 0) {
		return max ? isl_set_dim_max(isl_set_copy(input_set), 0)
				   : isl_set_dim_min(isl_set_copy(input_set), 0);
	}
	isl_size nbre_params = isl_set_dim(input_set, isl_dim_param);
	isl_set *trans_set =
		isl_set_move_dims(isl_set_copy(input_set), isl_dim_param, nbre_params,
						  isl_dim_set, 0, mode - 1);
	isl_pw_aff *bound = max ? isl_set_dim_max(isl_set_copy(trans_set), 0)
							: isl_set_dim_min(isl_set_copy(trans_set), 0);
	isl_set_free(trans_set);
	return bound;
}

/* Emit the assignments of the dimensions inner to the main variable to the
 * lexicographically first point of the domain where main variable == m (a
 * variable named "m" must exist in the generated code). */
static void trahrhe_emit_inner_lexmin(isl_set *input_set, unsigned mode,
									  FILE *input_header_file) {
	size_t nb_param = isl_set_dim(input_set, isl_dim_param);
	size_t nb_var = isl_set_dim(input_set, isl_dim_out);

	// Adding constraint main_var=m
	isl_set *input_set_copy = isl_set_copy(input_set);
	input_set_copy = isl_set_add_dims(input_set_copy, isl_dim_param, 1);
	input_set_copy =
		isl_set_set_dim_name(input_set_copy, isl_dim_param, nb_param, "m");

	isl_space *space = isl_set_get_space(input_set_copy);
	isl_local_space *ls = isl_local_space_from_space(space);
	isl_constraint *c = isl_constraint_alloc_equality(isl_local_space_copy(ls));
	isl_local_space_free(ls);
	c = isl_constraint_set_coefficient_si(c, isl_dim_out,
										  mode == 0 ? 0 : mode - 1, 1);
	c = isl_constraint_set_coefficient_si(c, isl_dim_param, nb_param, -1);
	input_set_copy = isl_set_add_constraint(input_set_copy, c);

	if (mode == 0) {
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
		isl_set *lex = isl_set_lexmin(isl_set_copy(input_set_copy));
		for (size_t j = 1; j < nb_var; j++) {
			isl_pw_aff *dim_min = isl_set_dim_min(isl_set_copy(lex), j);
			isl_pw_aff_to_c_if_statement(
				dim_min, input_header_file,
				isl_set_get_dim_name(input_set_copy, isl_dim_out, j));
			isl_pw_aff_free(dim_min);
		}
		isl_set_free(lex);
	} else {
		for (size_t k = mode; k < nb_var; k++) {

			isl_space *space = isl_set_get_space(input_set_copy);
			int nbre_params = isl_space_dim(space, isl_dim_param);
			isl_set *trans_set =
				isl_set_move_dims(isl_set_copy(input_set_copy), isl_dim_param,
								  nbre_params, isl_dim_set, 0, k);
			isl_pw_aff *dim_min = isl_set_dim_min(isl_set_copy(trans_set), 0);
			isl_pw_aff_to_c_if_statement(
				dim_min, input_header_file,
				isl_set_get_dim_name(trans_set, isl_dim_out, 0));
			isl_pw_aff_free(dim_min);
			isl_space_free(space);
			isl_set_free(trans_set);
		}
	}
	isl_set_free(input_set_copy);
}

/* Emit <function>_first_rank(m, ...): rank of the first point of the domain
 * where the main variable equals m (what the dichotomic search probes). */
static void trahrhe_emit_first_rank_function(isl_set *input_set, unsigned mode,
											 FILE *file) {
	size_t nb_var = isl_set_dim(input_set, isl_dim_out);
	size_t main_dim = mode == 0 ? 0 : mode - 1;
	char *function_name, *ranking_function_name;
	trahrhe_function_names(input_set, mode, "_first_rank", &function_name,
						   &ranking_function_name);

	fprintf(file, "static inline long int %s(long int m", function_name);
	trahrhe_print_outer_args(input_set, mode, true, file);
	fprintf(file, ")\n{\n");

	/* inner dims (and, in tiling mode, every dim but the main one) */
	bool first = true;
	for (size_t d = 0; d < nb_var; d++) {
		if (d == main_dim || (mode > 1 && d < main_dim)) {
			continue;
		}
		fprintf(file, "%s%s", first ? "\tlong int " : ", ",
				isl_set_get_dim_name(input_set, isl_dim_out, d));
		first = false;
	}
	if (!first) {
		fprintf(file, ";\n");
	}

	trahrhe_emit_inner_lexmin(input_set, mode, file);

	/* same argument order as the probe of the dichotomic search */
	fprintf(file, "\treturn %s(", ranking_function_name);
	for (size_t d = 0; d < nb_var; d++) {
		fprintf(file, "%s%s", d == 0 ? "" : ", ",
				d == main_dim ? "m"
							  : isl_set_get_dim_name(input_set, isl_dim_out, d));
	}
	isl_size nb_param = isl_set_dim(input_set, isl_dim_param);
	for (isl_size i = 0; i < nb_param; i++) {
		fprintf(file, ", %s", isl_set_get_dim_name(input_set, isl_dim_param, i));
	}
	fprintf(file, ");\n}\n");

	free(function_name);
	free(ranking_function_name);
}

static int trahrhe_emit_dichotomic_function(isl_set *input_set,
											FILE *input_header_file,
											unsigned mode, const char *suffix);

int isl_set_to_c_dichotomic_function_str(isl_set *input_set,
										 FILE *input_header_file,
										 unsigned mode) {
	return trahrhe_emit_dichotomic_function(input_set, input_header_file, mode,
											"");
}

static int trahrhe_emit_dichotomic_function(isl_set *input_set,
											FILE *input_header_file,
											unsigned mode, const char *suffix) {
	isl_ctx *printer_ctx = isl_set_get_ctx(input_set);

	isl_printer *p = isl_printer_to_str(printer_ctx);

	p = isl_printer_set_output_format(p, ISL_FORMAT_C);

	isl_size _nb_param = isl_set_dim(input_set, isl_dim_param);
	isl_size _nb_var = isl_set_dim(input_set, isl_dim_out);
	if (_nb_param < 0 || _nb_var < 0) {
		fprintf(stderr, "Error: Failed to get dimension number\n");
		return -1;
	}
	size_t nb_param = _nb_param;
	size_t nb_var = _nb_var;

	const char *main_var =
		isl_set_get_dim_name(input_set, isl_dim_out, mode == 0 ? 0 : mode - 1);
	char *function_name;
	char *ranking_function_name;
	trahrhe_function_names(input_set, mode, suffix, &function_name,
						   &ranking_function_name);

	fprintf(input_header_file,
			"/************************************** %s "
			"**************************************/\n"
			"static inline long int %s(long int pc",
			function_name, function_name);

	if (mode > 1) {
		for (size_t i = 0; i < mode - 1; i++) {
			fprintf(input_header_file, ",long int %s",
					isl_set_get_dim_name(input_set, isl_dim_out, i));
		}
	}

	if (nb_param > 0) {
		for (size_t i = 0; i < nb_param; i++) {
			fprintf(input_header_file, ",long int %s",
					isl_set_get_dim_name(input_set, isl_dim_param, i));
		}
	}
	fprintf(input_header_file, ")\n"
							   "{\n");

	if (mode == 0) {
		fprintf(input_header_file, "\tlong int %s",
				isl_set_get_dim_name(input_set, isl_dim_set, 0));
		for (size_t i = 1; i < nb_var; i++) {
			fprintf(input_header_file, ", %s",
					isl_set_get_dim_name(input_set, isl_dim_set, i));
		}
		fprintf(input_header_file, ";\n");
	} else {
		fprintf(input_header_file, "\tlong int %s",
				isl_set_get_dim_name(input_set, isl_dim_set, mode - 1));
		for (size_t i = mode; i < nb_var; i++) {
			fprintf(input_header_file, ", %s",
					isl_set_get_dim_name(input_set, isl_dim_set, i));
		}
		fprintf(input_header_file, ";\n");
	}

	fprintf(input_header_file, "\tlong int upper_bound;\n"
							   "\tlong int fixed_upper_bound;\n"
							   "\tlong int m, rank;\n"
							   "\n");
	isl_pw_aff *main_var_min;

	/* TODO: the input_set may contain basic sets where card=infty, which yields
	 * no min or max. Those bsets should be removed from the input set using
	 * isl_set_foreach_basic_set */
	if (mode == 0) {
		main_var_min = isl_set_dim_min(isl_set_copy(input_set), 0);
	} else {
		isl_space *space = isl_set_get_space(input_set);
		int nbre_params = isl_space_dim(space, isl_dim_param);
		isl_set *trans_set =
			isl_set_move_dims(isl_set_copy(input_set), isl_dim_param,
							  nbre_params, isl_dim_set, 0, mode - 1);

		main_var_min = isl_set_dim_min(isl_set_copy(trans_set), 0);
		isl_space_free(space);
		isl_set_free(trans_set);
	}
	isl_pw_aff_to_c_if_statement(main_var_min, input_header_file, main_var);
	isl_pw_aff_free(main_var_min);
	fprintf(input_header_file, "\n");
	isl_pw_aff *upper_bound_max;

	if (mode == 0) {
		upper_bound_max = isl_set_dim_max(isl_set_copy(input_set), 0);
	} else {
		isl_space *space = isl_set_get_space(input_set);
		int nbre_params = isl_space_dim(space, isl_dim_param);
		isl_set *trans_set =
			isl_set_move_dims(isl_set_copy(input_set), isl_dim_param,
							  nbre_params, isl_dim_set, 0, mode - 1);
		upper_bound_max = isl_set_dim_max(isl_set_copy(trans_set), 0);
		isl_space_free(space);
		isl_set_free(trans_set);
	}

	isl_pw_aff_to_c_if_statement(upper_bound_max, input_header_file,
								 "upper_bound");

	isl_pw_aff_to_c_if_statement(upper_bound_max, input_header_file,
								 "fixed_upper_bound");
	isl_pw_aff_free(upper_bound_max);

	fprintf(input_header_file,
			"\n"
			"\twhile (%s+1 < upper_bound)\n"
			"\t{\n"
			"\t\tm = (%s + upper_bound)/2;\n\n",
			main_var, main_var);

	trahrhe_emit_inner_lexmin(input_set, mode, input_header_file);
	fprintf(input_header_file, "\n");
	fprintf(input_header_file, "\t\trank = %s(", ranking_function_name);

	if (mode < 2) {
		fprintf(input_header_file, "m");

		for (size_t l = 1; l < nb_var; l++) {
			fprintf(input_header_file, ", %s",
					isl_set_get_dim_name(input_set, isl_dim_out, l));
		}
	} else {
		for (size_t n = 0; n < mode - 1; n++) {
			fprintf(input_header_file, "%s, ",
					isl_set_get_dim_name(input_set, isl_dim_out, n));
		}
		fprintf(input_header_file, "m");
		for (size_t o = mode; o < nb_var; o++) {
			fprintf(input_header_file, ", %s",
					isl_set_get_dim_name(input_set, isl_dim_out, o));
		}
	}

	if (nb_param > 0) {
		for (size_t i = 0; i < nb_param; i++) {
			fprintf(input_header_file, ", %s",
					isl_set_get_dim_name(input_set, isl_dim_param, i));
		}
	}
	fprintf(input_header_file, ");\n");

	fprintf(input_header_file,
			"\n"
			"\t\tif (rank <= pc) {\n"
			"\t\t\t%s = m;\n"
			"\t\t} else {\n"
			"\t\t\tupper_bound = m;\n"
			"\t\t}\n"
			"\t}\n"
			"\tif (%s+1==fixed_upper_bound) {\n"
			"\t\tm=%s+1;\n\n",
			main_var, main_var, main_var);
	trahrhe_emit_inner_lexmin(input_set, mode, input_header_file);

	fprintf(input_header_file, "\t\trank = %s(", ranking_function_name);
	if (mode < 2) {
		fprintf(input_header_file, "m");

		for (size_t l = 1; l < nb_var; l++) {
			fprintf(input_header_file, ", %s",
					isl_set_get_dim_name(input_set, isl_dim_out, l));
		}
	} else {
		for (size_t n = 0; n < mode - 1; n++) {
			fprintf(input_header_file, "%s, ",
					isl_set_get_dim_name(input_set, isl_dim_out, n));
		}
		fprintf(input_header_file, "%s+1", main_var);
		for (size_t o = mode; o < nb_var; o++) {
			fprintf(input_header_file, ", %s",
					isl_set_get_dim_name(input_set, isl_dim_out, o));
		}
	}

	if (nb_param > 0) {
		for (size_t i = 0; i < nb_param; i++) {
			fprintf(input_header_file, ", %s",
					isl_set_get_dim_name(input_set, isl_dim_param, i));
		}
	}

	fprintf(input_header_file, ");\n");
	fprintf(input_header_file, "\t\tif (rank<=pc) %s++;\n", main_var);
	fprintf(input_header_file, "\t}\n");

	fprintf(input_header_file,
			"\treturn %s;\n"
			"}\n",
			main_var);

	isl_printer_free(p);

	free(function_name);
	free(ranking_function_name);

	return 0;
}

static int trahrhe_emit_closed_form_function(isl_set *input_set,
											 char *trahrhe_expressions,
											 FILE *input_header_file,
											 unsigned mode);

/*
 * Exact inversion (-n). The closed forms computed with maxima are not always
 * right (wrong root branch, off-by-one lexmin of a ranking piece, pieces
 * maxima cannot solve...), so the generated function is:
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
 */
int isl_set_and_trahrhe_expressions_to_c_function_str(isl_set *input_set,
													  char *trahrhe_expressions,
													  FILE *input_header_file,
													  unsigned mode) {
	FILE *f = input_header_file;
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

	if (trahrhe_emit_closed_form_function(input_set, trahrhe_expressions, f,
										  mode) != 0 ||
		trahrhe_emit_dichotomic_function(input_set, f, mode, "_dichotomy") !=
			0) {
		return -1;
	}
	trahrhe_emit_first_rank_function(input_set, mode, f);

	char *name, *ranking_name;
	trahrhe_function_names(input_set, mode, "", &name, &ranking_name);

	fprintf(f,
			"/************************************** %s "
			"**************************************/\n"
			"static inline long int %s(long int pc",
			name, name);
	trahrhe_print_outer_args(input_set, mode, true, f);
	fprintf(f, ")\n{\n"
			   "\tlong int trahrhe_lb = 1, trahrhe_ub = 0;\n");

	isl_pw_aff *bound = trahrhe_main_var_bound(input_set, mode, false);
	isl_pw_aff_to_c_if_statement(bound, f, "trahrhe_lb");
	isl_pw_aff_free(bound);
	bound = trahrhe_main_var_bound(input_set, mode, true);
	isl_pw_aff_to_c_if_statement(bound, f, "trahrhe_ub");
	isl_pw_aff_free(bound);

	fprintf(f, "\tlong int trahrhe_c = %s_closed_form(pc", name);
	trahrhe_print_outer_args(input_set, mode, false, f);
	fprintf(f, ");\n"
			   "\tif (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c "
			   "&& trahrhe_c <= trahrhe_ub\n"
			   "\t    && %s_first_rank(trahrhe_c",
			name);
	trahrhe_print_outer_args(input_set, mode, false, f);
	fprintf(f, ") <= pc\n"
			   "\t    && (trahrhe_c == trahrhe_ub || %s_first_rank(trahrhe_c + 1",
			name);
	trahrhe_print_outer_args(input_set, mode, false, f);
	fprintf(f, ") > pc))\n"
			   "\t\treturn trahrhe_c;\n"
			   "\tTRAHRHE_FALLBACK(\"%s\");\n"
			   "\treturn %s_dichotomy(pc",
			name, name);
	trahrhe_print_outer_args(input_set, mode, false, f);
	fprintf(f, ");\n}\n");

	free(name);
	free(ranking_name);
	return 0;
}

static int trahrhe_emit_closed_form_function(isl_set *input_set,
											 char *trahrhe_expressions,
											 FILE *input_header_file,
											 unsigned mode) {

	isl_ctx *printer_ctx = isl_set_get_ctx(input_set);

	isl_printer *p = isl_printer_to_str(printer_ctx);

	p = isl_printer_set_output_format(p, ISL_FORMAT_C);

	isl_size _nb_param = isl_set_dim(input_set, isl_dim_param);
	isl_size _nb_var = isl_set_dim(input_set, isl_dim_out);
	if (_nb_param < 0 || _nb_var < 0) {
		fprintf(stderr, "Error: Failed to get dimension number\n");
		return -1;
	}
	size_t nb_param = _nb_param;

	const char *main_var =
		isl_set_get_dim_name(input_set, isl_dim_out, mode == 0 ? 0 : mode - 1);
	char *function_name;
	char *ranking_function_name;
	trahrhe_function_names(input_set, mode, "_closed_form", &function_name,
						   &ranking_function_name);

	fprintf(input_header_file,
			"/************************************** %s "
			"**************************************/\n"
			"static inline long int %s(long int pc",
			function_name, function_name);

	if (mode > 1) {
		for (size_t i = 0; i < mode - 1; i++) {
			fprintf(input_header_file, ",long int %s",
					isl_set_get_dim_name(input_set, isl_dim_out, i));
		}
	}

	if (nb_param > 0) {
		for (size_t i = 0; i < nb_param; i++) {
			fprintf(input_header_file, ",long int %s",
					isl_set_get_dim_name(input_set, isl_dim_param, i));
		}
	}
	fprintf(input_header_file, ")\n"
							   "{\n");

	fprintf(input_header_file, "    long int %s;\n\n", main_var);

	_IF_DEBUG(
		fprintf(stderr, "trahrhe_expressions: %s\n", trahrhe_expressions));

	// get the lenght of the list to iterate through it
	int nb_expression = trahrhe_count_chars(trahrhe_expressions, ';');

	char *start_expr;
	char *start_cond_expr;
	char *start_cond;
	char *context = nullptr; // For strtok_r
	char *token;

	token = strtok_r(trahrhe_expressions, ";", &context);
	// printf("===> trahrhe_expressions : %s === token %s\n",
	// trahrhe_expressions, token);

	if (token == nullptr) {
		/* no expression at all (maxima found no solution) */
		fprintf(input_header_file, "    return TRAHRHE_NO_SOLUTION;\n"
								   "}\n");
		free(function_name);
		free(ranking_function_name);
		isl_printer_free(p);
		return 0;
	} else if (!strchr(token, '?')) {
		fprintf(input_header_file,
				"    return %s;\n"
				"}\n",
				token);
		free(function_name);
		free(ranking_function_name);
		isl_printer_free(p);
		return 0;
	} else {
		// Loop through the polynomials
		for (int i = 0; i < nb_expression; i++) {
			char *subcontext = nullptr;
			// Split the token into expression and condition based on '?'
			start_cond = strtok_r(token, "?", &subcontext);
			start_cond_expr = strtok_r(nullptr, "!", &subcontext);
			start_expr = strtok_r(nullptr, "?", &subcontext);

			// Trim spaces
			while (*start_expr == ' ')
				start_expr++;
			while (*start_cond_expr == ' ')
				start_cond_expr++;
			while (*start_cond == ' ')
				start_cond++;

			if (strlen(start_expr) ==
				1) // test to exclude the "0" case that the parser doesnt handle
				   // (may be too general but works fine)
			{
				fprintf(input_header_file,
						"    if(%s)\n"
						"    {\n"
						"        %s = %s;\n"
						"        if %s\n"
						"          return %s;\n"
						"    }\n",
						start_cond, main_var, start_expr, start_cond_expr,
						main_var);
			} else {
				// Use Maxima2Cfloat parser to convert Maxima syntax to C
				// syntax
				char *input_str = calloc(strlen(start_expr) + 2, sizeof(char));
				snprintf(input_str, strlen(start_expr) + 2, "%s;", start_expr);

				char *buffer = nullptr;

				YY_BUFFER_STATE buf = maxima2cfloat__scan_string(input_str);
				int rv = maxima2cfloat_parse(&buffer);
				if (rv != 0) {
					fprintf(stderr, "Error parsing input string: %s\n%s\n",
							rv == 1	  ? "syntax error"
							: rv == 2 ? "memory exhaustion"
									  : "unknown error",
							input_str);
					maxima2cfloat__delete_buffer(buf);
					maxima2cfloat_lex_destroy();
					free(input_str);
					free(buffer);
					free(function_name);
					free(ranking_function_name);
					isl_printer_free(p);
					return -1;
				}

				// sprintf(c_str_calculation, "%s", buffer);

				fprintf(input_header_file,
						"    if(%s)\n"
						"    {\n"
						"        %s = %s;\n"
						"        if %s\n"
						"          return %s;\n"
						"    }\n",
						start_cond, main_var, buffer, start_cond_expr,
						main_var);

				maxima2cfloat__delete_buffer(buf);
				maxima2cfloat_lex_destroy();

				free(input_str);
				free(buffer);
			}

			// Get the next token for the loop
			token = strtok_r(nullptr, ";", &context);
		}
	}

	/* no case applies: let the caller fall back to the dichotomic search */
	fprintf(input_header_file, "    return TRAHRHE_NO_SOLUTION;\n"
							   "}\n");

	free(function_name);
	free(ranking_function_name);

	isl_printer_free(p);
	return 0;
}

// Generate the trahrhe_header.h file from the domain, Ehrhart polynomial and
// ranking polynomial
int generate_header(__isl_keep isl_set *input_set,
					__isl_keep isl_pw_qpolynomial *input_ehrhart,
					__isl_keep isl_pw_qpolynomial *input_ranking,
					char **trahrhe_expressions, FILE *header_file) {
	// printf("### Printing header ###\n\n");

	isl_size _nb_var = isl_set_dim(input_set, isl_dim_out);
	if (_nb_var < 0) {
		fprintf(stderr, "Error: Failed to get dimension number\n");
		return -1;
	}
	size_t nb_var = _nb_var;

	fprintf(header_file,
			"#include <stdio.h>\n"
			"#include <stdlib.h>\n"
			"#include <math.h>\n"
			"#include <complex.h>\n\n"
			"#ifndef ceild\n"
			"#define ceild(n,d)  (((n)<0) ? -((-(n))/(d)) : ((n)+(d)-1)/(d))\n"
			"#endif\n"
			"#ifndef floord\n"
			"#define floord(n,d) (((n)<0) ? -((-(n)+(d)-1)/(d)) : (n)/(d))\n"
			"#endif\n"
			"#ifndef max\n"
			"#define max(x,y)    ((x) > (y)? (x) : (y))\n"
			"#endif\n"
			"#ifndef min\n"
			"#define min(x,y)    ((x) < (y)? (x) : (y))\n"
			"#endif\n\n");

	int rc = 0;
	rc |= isl_pw_qpolynomial_to_c_function_str(input_ehrhart, input_set, 0,
											   header_file);

	rc |= isl_pw_qpolynomial_to_c_function_str(input_ranking, input_set, 1,
											   header_file);

	for (size_t i = 1; i < nb_var + 1 && rc == 0; i++) {
		if (trahrhe_expressions[i - 1] != nullptr) {
			rc |= isl_set_and_trahrhe_expressions_to_c_function_str(
				input_set, trahrhe_expressions[i - 1], header_file, i);
		} else {
			rc |= isl_set_to_c_dichotomic_function_str(input_set, header_file,
													   i);
		}
	}

	return rc == 0 ? 0 : -1;
}

// Generate the trahrhe_tiling_header.h file from the domains, Ehrhart
// polynomials and ranking polynomials
int generate_tiling_header(__isl_keep isl_set *input_set,
						   isl_pw_qpolynomial *input_ehrhart,
						   isl_pw_qpolynomial *input_ranking,
						   isl_set **input_tiling_set,
						   isl_pw_qpolynomial **input_tiling_ehrhart,
						   isl_pw_qpolynomial **input_tiling_ranking,
						   int input_tiling_level, char **trahrhe_expressions,
						   FILE *header_file, int gen_header_level) {
	// printf("### Printing tiling header ###\n\n");

	fprintf(header_file,
			"#include <stdio.h>\n"
			"#include <stdlib.h>\n"
			"#include <math.h>\n"
			"#include <complex.h>\n\n"
			"#ifndef ceild\n"
			"#define ceild(n,d)  (((n)<0) ? -((-(n))/(d)) : ((n)+(d)-1)/(d))\n"
			"#endif\n"
			"#ifndef floord\n"
			"#define floord(n,d) (((n)<0) ? -((-(n)+(d)-1)/(d)) : (n)/(d))\n"
			"#endif\n"
			"#ifndef max\n"
			"#define max(x,y)    ((x) > (y)? (x) : (y))\n"
			"#endif\n"
			"#ifndef min\n"
			"#define min(x,y)    ((x) < (y)? (x) : (y))\n"
			"#endif\n\n");

	int rc = 0;
	if (gen_header_level <= 0) {

		rc |= isl_pw_qpolynomial_to_c_function_str(input_ehrhart, input_set, 2,
												   header_file);

		rc |= isl_pw_qpolynomial_to_c_function_str(input_ranking, input_set, 3,
												   header_file);

		if (trahrhe_expressions[0] != nullptr) {
			rc |= isl_set_and_trahrhe_expressions_to_c_function_str(
				input_set, trahrhe_expressions[0], header_file, 0);
		} else {
			rc |= isl_set_to_c_dichotomic_function_str(input_set, header_file,
													   0);
		}
	}
	int nb_prog_param = isl_set_dim(input_set, isl_dim_param);
	for (int i = 0; i < input_tiling_level - 1 && rc == 0; i++) {
		if (gen_header_level == -1 || gen_header_level == i + 1) {
			rc |= isl_pw_qpolynomial_to_c_function_str(
				input_tiling_ehrhart[i], input_tiling_set[i], 2, header_file);

			rc |= isl_pw_qpolynomial_max_to_c_function_str(
				input_tiling_ehrhart[i], input_tiling_set[i], nb_prog_param,
				header_file);

			rc |= isl_pw_qpolynomial_to_c_function_str(
				input_tiling_ranking[i], input_tiling_set[i], 3, header_file);

			if (trahrhe_expressions[i + 1] != nullptr) {
				rc |= isl_set_and_trahrhe_expressions_to_c_function_str(
					input_tiling_set[i], trahrhe_expressions[i + 1],
					header_file, 0);
			} else {
				rc |= isl_set_to_c_dichotomic_function_str(input_tiling_set[i],
														   header_file, 0);
			}
		}
	}
	return rc == 0 ? 0 : -1;
}

// Proper print to display every isl_pw_qpolynomial case, polynomial_type = 1
// for ranking and 0 for Ehrhart
void print_pw_qpolynomial(FILE *fd, isl_pw_qpolynomial *input_pw_qpolynomial,
						  int polynomial_type) {
	int nb_poly = isl_pw_qpolynomial_n_piece(input_pw_qpolynomial);

	const char *str_polynomial_type;

	if (polynomial_type == 0) {
		str_polynomial_type = "Ehrhart";
	} else {
		str_polynomial_type = "Ranking";
	}

	// Copy the input string to a modifiable buffer
	char *str_input_pw_qpolynomial =
		isl_pw_qpolynomial_to_str(input_pw_qpolynomial);
	char *str_input_pw_qpolynomial_ptr = str_input_pw_qpolynomial;
	char *start_expr;
	char *start_cond;
	char *context = nullptr; // For strtok_r
	char *token;

	// Remove the enclosing brackets and split by semicolon first
	str_input_pw_qpolynomial = strchr(str_input_pw_qpolynomial, '{') + 1;
	char *end_brace = strrchr(str_input_pw_qpolynomial, '}');
	*end_brace = '\0'; // Terminate string before the last closing brace

	token = strtok_r(str_input_pw_qpolynomial, ";", &context);

	fprintf(fd,
			"==== %s Polynomials ====\n"
			"-----------------------------\n",
			str_polynomial_type);

	if (!strchr(token, ':')) {
		fprintf(fd,
				"Case no. 1\n"
				"----------\n"
				"Validity domain :\n"
				"    Whole domain\n"
				"%s Expression :\n"
				"    %s\n\n",
				str_polynomial_type, token);
	} else {
		// Loop through the Ehrhart polynomials
		for (int i = 0; i < nb_poly; i++) {

			// Split the token into expression and condition based on ':'
			start_expr = strtok_r(token, ":", &token);
			start_cond = strtok_r(nullptr, ":", &token);

			// Trim spaces
			while (*start_expr == ' ')
				start_expr++;
			while (*start_cond == ' ')
				start_cond++;

			fprintf(fd,
					"Case no. %d\n"
					"----------\n"
					"Validity domain :\n"
					"    %s\n"
					"%s Expression :\n"
					"    %s\n\n",
					i, start_cond, str_polynomial_type, start_expr);

			// Get the next token for the loop
			token = strtok_r(nullptr, ";", &context);
		}
	}
	free(str_input_pw_qpolynomial_ptr);
}

// Proper print to display the Trahrhe expressions
void print_trahrhe_expressions(FILE *fd, char **trahrhe_expressions,
							   isl_set *set, int nb_var) {
	for (int i = 0; i < nb_var; i++) {
		fprintf(fd,
				"==== %s Trahrhe expressions ====\n"
				"-------------------------------\n",
				isl_set_get_dim_name(set, isl_dim_set, i));

		if (trahrhe_expressions[i] != nullptr) {
			char *local_copy = strdup(trahrhe_expressions[i]);

			int nb_expression = trahrhe_count_chars(local_copy, ';');

			char *start_expr;
			char *start_cond;
			char *token_ctx = nullptr; // For strtok_r
			char *token;

			token = strtok_r(local_copy, ";", &token_ctx);
			// printf("===> local_copy : %s === token %s\n", local_copy, token);

			if (!strchr(token, '?')) {
				fprintf(fd,
						"Case no. %d\n"
						"----------\n"
						"Trahrhe Expression :\n"
						"    %s\n\n",
						i, token);
			} else {
				// Loop through the polynomials
				for (int j = 0; j < nb_expression; j++) {
					// Split the token into expression and condition based on
					// '?'
					char *cond_ctx = nullptr;
					start_cond = strtok_r(token, "?", &cond_ctx);
					start_expr = strtok_r(nullptr, "?", &cond_ctx);

					// Trim spaces
					while (*start_expr == ' ') {
						start_expr++;
					}
					while (*start_cond == ' ') {
						start_cond++;
					}
					fprintf(fd,
							"Case no. %d\n"
							"----------\n"
							"Validity domain :\n"
							"    %s\n"
							"Trahrhe Expression :\n"
							"    %s\n\n",
							j, start_cond, start_expr);

					// Get the next token for the loop
					token = strtok_r(nullptr, ";", &token_ctx);
				}
			}
			free(local_copy);
		}
	}
}
