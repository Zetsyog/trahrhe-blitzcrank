#include <stddef.h>
#ifndef __STDC_WANT_LIB_EXT1__
#define __STDC_WANT_LIB_EXT1__ 1
#else
#undef __STDC_WANT_LIB_EXT1__
#define __STDC_WANT_LIB_EXT1__ 1
#endif

#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#include <isl/ctx.h>
#include <isl/map_type.h>
#include <isl/polynomial_type.h>
#include <isl/printer.h>
#include <isl/printer_type.h>
#include <isl/set.h>

#include <trahrhe/options.h>
#include <trahrhe/trahrhe.h>

#define TRAHRHE_LOG(opt, ...)                                                  \
	do {                                                                       \
		if (!opt->quiet) {                                                     \
			fprintf(stderr, "%s", "[trahrhe-cli] ");                           \
			fprintf(stderr, __VA_ARGS__);                                      \
		}                                                                      \
	} while (0)

#define TRAHRHE_OUTPUT_FILE stderr

void trahrhe_print(trahrhe_options_t *options, trahrhe_context_t *context,
				   FILE *fp, size_t trahrhe_expressions_len,
				   char **trahrhe_expressions) {
	isl_ctx *isl_ctx = trahrhe_context_get_isl_ctx(context);
	isl_printer *p = isl_printer_to_file(isl_ctx, fp);

	isl_set *domain = trahrhe_context_get_input_domain(context);
	size_t tiling_level = trahrhe_context_get_tile_level(context);

	size_t npolynomials = 0;
	isl_pw_qpolynomial **ehrhart_polynomials =
		trahrhe_get_ehrhart_polynomials(context, &npolynomials);
	size_t nranking = 0;
	isl_pw_qpolynomial **ranking_polynomials =
		trahrhe_get_ranking_polynomials(context, &nranking);
	if (ehrhart_polynomials == nullptr || ranking_polynomials == nullptr) {
		TRAHRHE_LOG(options, "failed to print polynomials\n");
		return;
	}

	// TODO: write prettier output with some awesome formatting and ascii art
	fprintf(fp, "Trahrhe computations:\n");
	fprintf(fp, "Domain:\n");
	p = isl_printer_print_set(p, domain);
	fprintf(fp, "\n");

	for (size_t i = 0; i < npolynomials; i++) {
		fprintf(fp, "\n");
		if (tiling_level > 0) {
			fprintf(fp, "Tiling level %zu:\n", i);
		}

		fprintf(fp, "Ehrhart polynomial:\n");
		trahrhe_legacy_print_pw_qpolynomial(
			fp, ehrhart_polynomials[i], TRAHRHE_LEGACY_POLYNOMIAL_TYPE_EHRHART);
		fprintf(fp, "\n");
		fprintf(fp, "Ranking polynomial:\n");
		trahrhe_legacy_print_pw_qpolynomial(
			fp, ranking_polynomials[i], TRAHRHE_LEGACY_POLYNOMIAL_TYPE_RANKING);

		fprintf(fp, "Trahrhe expressions:\n");
		if (options->use_dichotomy) {
			fprintf(fp, "(no trahrhe expressions when dichotomy is enabled)\n");
			continue;
		}
		if (tiling_level < 1) {
			for (size_t j = 0; j < trahrhe_expressions_len; j++) {
				fprintf(fp, "%s\n", trahrhe_expressions[j]);
			}
		} else {
			if (i >= trahrhe_expressions_len) {
				continue;
			}
			fprintf(fp, "%s\n", trahrhe_expressions[i]);
		}
	}

	isl_set_free(domain);
	isl_printer_free(p);
}

int main(int argc, char **argv) {
	trahrhe_options_t *options = trahrhe_options_alloc();
	trahrhe_options_parse(options, argc, argv);

	/* Create trahrhe context */
	trahrhe_context_t *context = trahrhe_context_alloc();
	if (options->quiet) {
		trahrhe_context_set_verbosity(context, TRAHRHE_VERBOSITY_NONE);
	}

	trahrhe_context_set_tile_level(context, options->tile_level);
	trahrhe_context_set_use_dichotomy(context, options->use_dichotomy);

	/* Parse input domain */
	trahrhe_context_parse_input_domain(context, options->domain);

	// TODO: version
	TRAHRHE_LOG(options, "Starting trahrhe-blitzcrank cli v0.1\n");

	size_t npolynomials = 0;
	isl_pw_qpolynomial **ehrhart_polynomials;
	size_t nranking = 0;
	isl_pw_qpolynomial **ranking_polynomials;

	char **trahrhe_expressions = nullptr;
	size_t trahrhe_expressions_len = 0;

	clock_t start_time;
	clock_t end_time;
	start_time = clock();

	TRAHRHE_LOG(options, "computing Ehrhart polynomial...\n");
	ehrhart_polynomials =
		trahrhe_get_ehrhart_polynomials(context, &npolynomials);
	if (ehrhart_polynomials == nullptr) {
		TRAHRHE_LOG(options, "error: Failed to compute Ehrhart polynomial\n");
		trahrhe_context_free(context);
		trahrhe_options_free(options);
		return EXIT_FAILURE;
	}
	TRAHRHE_LOG(options, "computing ranking polynomials...\n");
	ranking_polynomials = trahrhe_get_ranking_polynomials(context, &nranking);
	if (ranking_polynomials == nullptr) {
		TRAHRHE_LOG(options, "error: Failed to compute ranking polynomials\n");
		trahrhe_context_free(context);
		trahrhe_options_free(options);
		return EXIT_FAILURE;
	}

	TRAHRHE_LOG(options, "computing trahrhe expressions...\n");
	trahrhe_expressions = trahrhe_get_inverted_polynomials_expr(
		context, &trahrhe_expressions_len);
	if (trahrhe_expressions == nullptr) {
		trahrhe_context_free(context);
		trahrhe_options_free(options);
		return EXIT_FAILURE;
	}

	end_time = clock();
	double computation_time = (double)(end_time - start_time) / CLOCKS_PER_SEC;
	double codegen_time = 0.0;

	if (options->header_path) {
		TRAHRHE_LOG(options, "generating header file...\n");
		FILE *header_file = fopen(options->header_path, "w");
		if (header_file == nullptr) {
			TRAHRHE_LOG(options, "error: Failed to open header file\n");
			goto _trahrhe_gen_end;
		}
		// TODO codegen
		start_time = clock();
		trahrhe_generate_header(context, header_file, trahrhe_expressions_len,
								trahrhe_expressions);
		end_time = clock();
		codegen_time = (double)(end_time - start_time) / CLOCKS_PER_SEC;
		fclose(header_file);
	}
_trahrhe_gen_end:

	if (options->print_results) {
		trahrhe_print(options, context, TRAHRHE_OUTPUT_FILE,
					  trahrhe_expressions_len, trahrhe_expressions);
	}

	TRAHRHE_LOG(options, "computation time: %.5f seconds\n", computation_time);
	if (options->header_path) {
		TRAHRHE_LOG(options, "codegen time: %.5f seconds\n", codegen_time);
	}

	if (trahrhe_expressions != nullptr) {
		for (size_t i = 0; i < trahrhe_expressions_len; i++) {
			free(trahrhe_expressions[i]);
		}
		free(trahrhe_expressions);
	}

	trahrhe_context_free(context);
	trahrhe_options_free(options);

	return EXIT_SUCCESS;
}