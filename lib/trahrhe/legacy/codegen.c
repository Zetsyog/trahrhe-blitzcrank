// g++ -o generateheader trahrhe_generate_header.c trahrhe_math.c
// -I/usr/local/include -L/usr/local/lib -lbarvinok -lisl -lgmp -lpolylibgmp
// -lntl -lpthread
//  -lglpk

//./generateheader "[N, M] -> { [i, j, k] : N >= 11 and M >= 101 and 0 <= i < N
// and i <= j < M and j < k < N }" -e -r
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
		exit(EXIT_FAILURE);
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

int isl_set_to_c_dichotomic_function_str(isl_set *input_set,
										 FILE *input_header_file,
										 unsigned mode) {
	isl_ctx *printer_ctx = isl_set_get_ctx(input_set);

	isl_printer *p = isl_printer_to_str(printer_ctx);

	p = isl_printer_set_output_format(p, ISL_FORMAT_C);

	isl_size _nb_param = isl_set_dim(input_set, isl_dim_param);
	isl_size _nb_var = isl_set_dim(input_set, isl_dim_out);
	if (_nb_param < 0 || _nb_var < 0) {
		fprintf(stderr, "Error: Failed to get dimension number\n");
		exit(EXIT_FAILURE);
	}
	size_t nb_param = _nb_param;
	size_t nb_var = _nb_var;

	const char *main_var;
	char *function_name = malloc(32 * sizeof(char));
	char *ranking_function_name = malloc(32 * sizeof(char));

	// Tiling mode
	if (mode == 0) {
		main_var = isl_set_get_dim_name(input_set, isl_dim_out, 0);
		sprintf(function_name, "%s_trahrhe_%s", main_var, main_var);
		sprintf(ranking_function_name, "%s_Ranking", main_var);
	} else {
		// Non tiling mode, indicate the rank of the var to consider
		main_var = isl_set_get_dim_name(input_set, isl_dim_out, mode - 1);
		sprintf(function_name, "trahrhe_%s", main_var);
		sprintf(ranking_function_name, "Ranking");
	}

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
		fprintf(input_header_file, "    long int %s",
				isl_set_get_dim_name(input_set, isl_dim_set, 0));
		for (size_t i = 1; i < nb_var; i++) {
			fprintf(input_header_file, ", %s",
					isl_set_get_dim_name(input_set, isl_dim_set, i));
		}
		fprintf(input_header_file, ";\n");
	} else {
		fprintf(input_header_file, "    long int %s",
				isl_set_get_dim_name(input_set, isl_dim_set, mode - 1));
		for (size_t i = mode; i < nb_var; i++) {
			fprintf(input_header_file, ", %s",
					isl_set_get_dim_name(input_set, isl_dim_set, i));
		}
		fprintf(input_header_file, ";\n");
	}

	fprintf(input_header_file, "    long int upper_bound;\n"
							   "    long int fixed_upper_bound;\n"
							   "    long int m, rank;\n"
							   "\n");

	isl_pw_aff *main_var_min = isl_set_dim_min(isl_set_copy(input_set), 0);
	isl_pw_aff_to_c_if_statement(main_var_min, input_header_file, main_var);
	isl_pw_aff_free(main_var_min);

	fprintf(input_header_file, "\n");

	isl_pw_aff *upper_bound_max = isl_set_dim_max(isl_set_copy(input_set), 0);
	isl_pw_aff_to_c_if_statement(upper_bound_max, input_header_file,
								 "upper_bound");

	isl_pw_aff_to_c_if_statement(upper_bound_max, input_header_file,
								 "fixed_upper_bound");
	isl_pw_aff_free(upper_bound_max);

	fprintf(input_header_file,
			"\n"
			"    while (%s+1 < upper_bound)\n"
			"    {\n"
			"        m = (%s + upper_bound)/2;\n\n",
			main_var, main_var);

	// Adding constraint main_var=m
	isl_set *input_set_copy = isl_set_copy(input_set);
	input_set_copy = isl_set_add_dims(input_set_copy, isl_dim_param, 1);
	input_set_copy =
		isl_set_set_dim_name(input_set_copy, isl_dim_param, nb_param, "m");

	isl_space *space = isl_set_get_space(input_set_copy);
	isl_local_space *ls = isl_local_space_from_space(space);
	isl_constraint *c;

	c = isl_constraint_alloc_equality(isl_local_space_copy(ls));
	isl_local_space_free(ls);

	if (mode == 0) {
		c = isl_constraint_set_coefficient_si(c, isl_dim_out, 0, 1);
	} else {
		c = isl_constraint_set_coefficient_si(c, isl_dim_out, mode - 1, 1);
	}
	c = isl_constraint_set_coefficient_si(c, isl_dim_param, nb_param, -1);

	input_set_copy = isl_set_add_constraint(input_set_copy, c);

	if (mode == 0) {
		for (size_t j = 1; j < nb_var; j++) {
			isl_pw_aff *dim_min =
				isl_set_dim_min(isl_set_copy(input_set_copy), j);
			isl_pw_aff_to_c_if_statement(
				dim_min, input_header_file,
				isl_set_get_dim_name(input_set_copy, isl_dim_out, j));
			isl_pw_aff_free(dim_min);
		}
	} else {
		for (size_t k = mode; k < nb_var; k++) {
			isl_pw_aff *dim_min =
				isl_set_dim_min(isl_set_copy(input_set_copy), k);
			isl_pw_aff_to_c_if_statement(
				dim_min, input_header_file,
				isl_set_get_dim_name(input_set_copy, isl_dim_out, k));
			isl_pw_aff_free(dim_min);
		}
	}

	fprintf(input_header_file,
			"\n"
			"        rank = %s(",
			ranking_function_name);

	if (mode < 2) {
		fprintf(input_header_file, "m");

		for (size_t l = 1; l < nb_var; l++) {
			fprintf(input_header_file, ", %s",
					isl_set_get_dim_name(input_set, isl_dim_out, l));
		}
		// if(mode == 0)
		// {
		//     for(int m = 0; m < nb_param; m++)
		//     {
		//         fprintf(input_header_file, ", %s",
		//         isl_set_get_dim_name(isl_set_copy(input_set), isl_dim_param,
		//         m));
		//     }
		// }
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
			"        if (rank <= pc)\n"
			"            %s = m;\n"
			"        else\n"
			"            upper_bound = m;\n"
			"\n"
			"        if (%s+1==fixed_upper_bound) {\n"
			"          m=%s+1;\n\n",
			main_var, main_var, main_var);
	isl_set_free(input_set_copy);
	/////ICI1
	// Adding constraint main_var=m
	input_set_copy = isl_set_copy(input_set);
	input_set_copy = isl_set_add_dims(input_set_copy, isl_dim_param, 1);
	input_set_copy =
		isl_set_set_dim_name(input_set_copy, isl_dim_param, nb_param, "m");

	space = isl_set_get_space(input_set_copy);
	ls = isl_local_space_from_space(space);

	c = isl_constraint_alloc_equality(isl_local_space_copy(ls));
	isl_local_space_free(ls);

	if (mode == 0) {
		c = isl_constraint_set_coefficient_si(c, isl_dim_out, 0, 1);
	} else {
		c = isl_constraint_set_coefficient_si(c, isl_dim_out, mode - 1, 1);
	}
	c = isl_constraint_set_coefficient_si(c, isl_dim_param, nb_param, -1);

	input_set_copy = isl_set_add_constraint(input_set_copy, c);

	if (mode == 0) {
		for (size_t j = 1; j < nb_var; j++) {
			isl_pw_aff *dim_min =
				isl_set_dim_min(isl_set_copy(input_set_copy), j);
			isl_pw_aff_to_c_if_statement(
				dim_min, input_header_file,
				isl_set_get_dim_name(input_set_copy, isl_dim_out, j));
			isl_pw_aff_free(dim_min);
		}
	} else {
		for (size_t k = mode; k < nb_var; k++) {
			isl_pw_aff *dim_min =
				isl_set_dim_min(isl_set_copy(input_set_copy), k);
			isl_pw_aff_to_c_if_statement(
				dim_min, input_header_file,
				isl_set_get_dim_name(input_set_copy, isl_dim_out, k));
			isl_pw_aff_free(dim_min);
		}
	}
	/////ICI2
	fprintf(input_header_file, "          rank = %s(", ranking_function_name);
	if (mode < 2) {
		fprintf(input_header_file, "m");

		for (size_t l = 1; l < nb_var; l++) {
			fprintf(input_header_file, ", %s",
					isl_set_get_dim_name(input_set, isl_dim_out, l));
		}
		// if(mode == 0)
		// {
		//     for(int m = 0; m < nb_param; m++)
		//     {
		//         fprintf(input_header_file, ", %s",
		//         isl_set_get_dim_name(isl_set_copy(input_set), isl_dim_param,
		//         m));
		//     }
		// }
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
	fprintf(input_header_file, "          if (rank<=pc) %s++;\n", main_var);

	fprintf(input_header_file,
			"        }\n"
			"    }\n"
			"\n"
			"    return %s;\n"
			"}\n",
			main_var);

	isl_printer_free(p);
	isl_set_free(input_set_copy);

	free(function_name);
	free(ranking_function_name);

	return 0;
}

int isl_set_and_trahrhe_expressions_to_c_function_str(isl_set *input_set,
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
		exit(EXIT_FAILURE);
	}
	size_t nb_param = _nb_param;
	size_t nb_var = _nb_var;

	const char *main_var =
		isl_set_get_dim_name(input_set, isl_dim_out, mode == 0 ? 0 : mode - 1);
	char *function_name = calloc(strlen(main_var) + 32, sizeof(char));
	if (function_name == nullptr) {
		fprintf(stderr, "Error: Failed to allocate memory for function name\n");
		exit(EXIT_FAILURE);
	}
	char *ranking_function_name = calloc(strlen(main_var) + 32, sizeof(char));
	if (ranking_function_name == nullptr) {
		fprintf(stderr,
				"Error: Failed to allocate memory for ranking function name\n");
		exit(EXIT_FAILURE);
	}

	// Tiling mode
	if (mode == 0) {
		sprintf(function_name, "%s_trahrhe_%s", main_var, main_var);
		sprintf(ranking_function_name, "%s_Ranking", main_var);
	} else {
		// Non tiling mode, indicate the rank of the var to consider
		sprintf(function_name, "trahrhe_%s", main_var);
		sprintf(ranking_function_name, "Ranking");
	}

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
		fprintf(input_header_file, "    long int %s",
				isl_set_get_dim_name(input_set, isl_dim_set, 0));
		for (size_t i = 1; i < nb_var; i++) {
			fprintf(input_header_file, ", %s",
					isl_set_get_dim_name(input_set, isl_dim_set, i));
		}
		fprintf(input_header_file, ";\n\n");
	} else {
		fprintf(input_header_file, "    long int %s",
				isl_set_get_dim_name(input_set, isl_dim_set, mode - 1));
		for (size_t i = mode; i < nb_var; i++) {
			fprintf(input_header_file, ", %s",
					isl_set_get_dim_name(input_set, isl_dim_set, i));
		}
		fprintf(input_header_file, ";\n\n");
	}

	_LOG_DEBUG("trahrhe_expressions: %s\n", trahrhe_expressions);

	// get the lenght of the list to iterate through it
	int nb_expression = trahrhe_count_chars(trahrhe_expressions, ';');

	char *start_expr;
	char *start_cond;
	char *context = nullptr; // For strtok_r
	char *token;

	token = strtok_r(trahrhe_expressions, ";", &context);
	// printf("===> trahrhe_expressions : %s === token %s\n",
	// trahrhe_expressions, token);

	if (!strchr(token, '?')) {
		fprintf(input_header_file,
				"    return %s;\n"
				"}\n",
				token);
		return 0;
	} else {
		// Loop through the polynomials
		for (int i = 0; i < nb_expression; i++) {
			char *subcontext = nullptr;
			// Split the token into expression and condition based on '?'
			start_cond = strtok_r(token, "?", &subcontext);
			start_expr = strtok_r(nullptr, "?", &subcontext);

			// Trim spaces
			while (*start_expr == ' ')
				start_expr++;
			while (*start_cond == ' ')
				start_cond++;

			if (strlen(start_expr) ==
				1) // test to exclude the "0" case that the parser doesnt handle
				   // (may be too general but works fine)
			{
				fprintf(input_header_file,
						"    if(%s)\n"
						"    {\n"
						"        return %s;\n"
						"    }\n",
						start_cond, start_expr);
			} else {
				// Use Maxima2Cfloat parser to convert Maxima syntax to C
				// syntax
				char *input_str = trahrhe_legacy_strcat(start_expr, ";");
				char *buffer = nullptr;

				YY_BUFFER_STATE buf = maxima2cfloat__scan_string(input_str);
				int rv = maxima2cfloat_parse(&buffer);
				if (rv == 1) {
					fprintf(stderr,
							"Error parsing input string: syntax error\n%s\n",
							input_str);
					exit(EXIT_FAILURE);
				} else if (rv == 2) {
					fprintf(
						stderr,
						"Error parsing input string: memory exhaustion\n%s\n",
						input_str);
					exit(EXIT_FAILURE);
				} else if (rv != 0) {
					fprintf(stderr,
							"Error parsing input string: unknown error\n%s\n",
							input_str);
					exit(EXIT_FAILURE);
				}

				// sprintf(c_str_calculation, "%s", buffer);

				fprintf(input_header_file,
						"    if(%s)\n"
						"    {\n"
						"        return %s;\n"
						"    }\n",
						start_cond, buffer);

				maxima2cfloat__delete_buffer(buf);
				maxima2cfloat_lex_destroy();

				free(input_str);
				free(buffer);
			}

			// Get the next token for the loop
			token = strtok_r(nullptr, ";", &context);
		}
	}

	fprintf(input_header_file,
			"    fprintf(stderr,\"Error %s: no corresponding domain\\n\");\n"
			"    exit(1);\n"
			"}\n",
			function_name);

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
					[[maybe_unused]] isl_pw_qpolynomial *input_pcmin,
					[[maybe_unused]] isl_pw_qpolynomial *input_pcmax,
					char **trahrhe_expressions, FILE *header_file) {
	// printf("### Printing header ###\n\n");

	isl_size _nb_var = isl_set_dim(input_set, isl_dim_out);
	if (_nb_var < 0) {
		fprintf(stderr, "Error: Failed to get dimension number\n");
		exit(EXIT_FAILURE);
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

	isl_pw_qpolynomial_to_c_function_str(input_ehrhart, input_set, 0,
										 header_file);

	isl_pw_qpolynomial_to_c_function_str(input_ranking, input_set, 1,
										 header_file);

	for (size_t i = 1; i < nb_var + 1; i++) {
		if (trahrhe_expressions[i - 1] != nullptr) {
			isl_set_and_trahrhe_expressions_to_c_function_str(
				input_set, trahrhe_expressions[i - 1], header_file, i);
		} else {
			isl_set_to_c_dichotomic_function_str(input_set, header_file, i);
		}
	}

	return 0;
}

// Generate the trahrhe_tiling_header.h file from the domains, Ehrhart
// polynomials and ranking polynomials
int generate_tiling_header(
	__isl_keep isl_set *input_set, isl_pw_qpolynomial *input_ehrhart,
	isl_pw_qpolynomial *input_ranking,
	[[maybe_unused]] isl_pw_qpolynomial *input_pcmin,
	[[maybe_unused]] isl_pw_qpolynomial *input_pcmax,
	isl_set **input_tiling_set, isl_pw_qpolynomial **input_tiling_ehrhart,
	isl_pw_qpolynomial **input_tiling_ranking,
	[[maybe_unused]] isl_pw_qpolynomial **input_tiling_pcmin,
	[[maybe_unused]] isl_pw_qpolynomial **input_tiling_pcmax,
	int input_tiling_level, char **trahrhe_expressions, FILE *header_file) {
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

	isl_pw_qpolynomial_to_c_function_str(input_ehrhart, input_set, 2,
										 header_file);

	isl_pw_qpolynomial_to_c_function_str(input_ranking, input_set, 3,
										 header_file);

	if (trahrhe_expressions[0] != nullptr) {
		isl_set_and_trahrhe_expressions_to_c_function_str(
			input_set, trahrhe_expressions[0], header_file, 0);
	} else {
		isl_set_to_c_dichotomic_function_str(input_set, header_file, 0);
	}

	for (int i = 0; i < input_tiling_level - 1; i++) {
		isl_pw_qpolynomial_to_c_function_str(
			input_tiling_ehrhart[i], input_tiling_set[i], 2, header_file);

		isl_pw_qpolynomial_to_c_function_str(
			input_tiling_ranking[i], input_tiling_set[i], 3, header_file);

		if (trahrhe_expressions[i + 1] != nullptr) {
			isl_set_and_trahrhe_expressions_to_c_function_str(
				input_tiling_set[i], trahrhe_expressions[i + 1], header_file,
				0);
		} else {
			isl_set_to_c_dichotomic_function_str(input_tiling_set[i],
												 header_file, 0);
		}
	}

	return 0;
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
			char *context = nullptr; // For strtok_r
			char *token;

			token = strtok_r(local_copy, ";", &context);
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
				for (int i = 0; i < nb_expression; i++) {
					// Split the token into expression and condition based on
					// '?'
					start_cond = strtok_r(token, "?", &token);
					start_expr = strtok_r(nullptr, "?", &token);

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
							"Trahrhe Expression :\n"
							"    %s\n\n",
							i, start_cond, start_expr);

					// Get the next token for the loop
					token = strtok_r(nullptr, ";", &context);
				}
			}
			free(local_copy);
		}
	}
}
// int main(int argc, char **argv) // int argc, char **argv
// {
//     const char *input_str = argv[1];

//     isl_ctx *test_ctx = isl_ctx_alloc();
//     struct isl_set *my_set = isl_set_read_from_str(test_ctx, input_str);
//     struct isl_set *temp_set = isl_set_read_from_str(test_ctx, input_str);

//     struct isl_set *my_transformed_set =
//     transform_domain_for_ranking_polynomials(my_set);

//     struct isl_pw_qpolynomial *ehrhart_polynomials =
//     card(isl_set_to_set(temp_set));

//     struct isl_pw_qpolynomial *ranking_polynomials =
//     card(my_transformed_set);

//     printf("----Ehrhart polynomials----> %s\n\n",
//     isl_pw_qpolynomial_to_str(ehrhart_polynomials));

//     printf("----Ranking polynomials----> %s\n\n",
//     isl_pw_qpolynomial_to_str(ranking_polynomials));

//     print_pw_qpolynomial(ranking_polynomials, 2);

//     generate_header(my_set, ehrhart_polynomials, ranking_polynomials);

//     return 0;
// }
