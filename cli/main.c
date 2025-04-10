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

void trahrhe_print(trahrhe_context_t *context, FILE *fp, size_t npolynomials,
				   isl_pw_qpolynomial **ehrhart_polynomials, size_t nranking,
				   isl_pw_qpolynomial **ranking_polynomials,
				   size_t trahrhe_expressions_len, char **trahrhe_expressions) {
	isl_ctx *isl_ctx = trahrhe_context_get_isl_ctx(context);
	isl_printer *p = isl_printer_to_file(isl_ctx, fp);
	isl_set *domain = trahrhe_context_get_input_domain(context);

	// TODO: write prettier output with some awesome formatting and ascii art
	fprintf(fp, "Trahrhe computations:\n");
	fprintf(fp, "Domain:\n");
	p = isl_printer_print_set(p, domain);
	fprintf(fp, "\n");
	fprintf(fp, "Ehrhart polynomial:\n");
	trahrhe_legacy_print_pw_qpolynomial(fp, ehrhart_polynomials[0],
										TRAHRHE_LEGACY_POLYNOMIAL_TYPE_EHRHART);
	fprintf(fp, "\n");
	fprintf(fp, "Ranking polynomial:\n");
	trahrhe_legacy_print_pw_qpolynomial(fp, ranking_polynomials[0],
										TRAHRHE_LEGACY_POLYNOMIAL_TYPE_RANKING);
	size_t ntiled_dim = trahrhe_context_get_tile_level(context);
	if (ntiled_dim == 0 && trahrhe_expressions_len > 0) {
		// TODO: print trahrhe expressions
	}

	if (ntiled_dim > 1) {
		for (size_t i = 1; i < ntiled_dim; i++) {
			if (i >= npolynomials || i >= nranking) {
				fprintf(fp, "Something weird happened\n");
				break;
			}
			fprintf(fp, "\n");
			fprintf(fp, "Tiling level %zu:\n", i);
			fprintf(fp, "Ehrhart polynomial:\n");
			trahrhe_legacy_print_pw_qpolynomial(
				fp, ehrhart_polynomials[i],
				TRAHRHE_LEGACY_POLYNOMIAL_TYPE_EHRHART);
			fprintf(fp, "\n");
			fprintf(fp, "Ranking polynomial:\n");
			trahrhe_legacy_print_pw_qpolynomial(
				fp, ranking_polynomials[i],
				TRAHRHE_LEGACY_POLYNOMIAL_TYPE_RANKING);
			if (trahrhe_expressions_len == 0) {
				continue;
			}
			fprintf(fp, "Trahrhe expressions:\n");
			// TODO
			fprintf(fp, "WIP\n");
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
	int trahrhe_expressions_len = 0;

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

	if (!options->use_dichotomy) {
		TRAHRHE_LOG(options, "computing trahrhe expressions...\n");
		// trahrhe_compute_inverted_polynomials(context,
		// &trahrhe_expressions_len,
		// &trahrhe_expressions); if (trahrhe_expressions == nullptr ||
		// trahrhe_expressions_len == 0) { 	TRAHRHE_LOG_ERROR(context, "Failed
		// to compute trahrhe expressions"); 	trahrhe_context_free(context);
		// 	trahrhe_options_free(options);
		// 	return EXIT_FAILURE;
		// }
	}

	end_time = clock();
	double computation_time = (double)(end_time - start_time) / CLOCKS_PER_SEC;
	double codegen_time = 0.0;

	if (options->header_path) {
		// TODO codegen
		start_time = clock();
		end_time = clock();
		codegen_time = (double)(end_time - start_time) / CLOCKS_PER_SEC;
	}

	if (options->print_results) {
		trahrhe_print(context, TRAHRHE_OUTPUT_FILE, npolynomials,
					  ehrhart_polynomials, nranking, ranking_polynomials,
					  trahrhe_expressions_len, trahrhe_expressions);
	}

	TRAHRHE_LOG(options, "computation time: %.5f seconds\n", computation_time);
	if (options->header_path) {
		TRAHRHE_LOG(options, "codegen time: %.5f seconds\n", codegen_time);
	}

	if (trahrhe_expressions != nullptr) {
		for (int i = 0; i < trahrhe_expressions_len; i++) {
			free(trahrhe_expressions[i]);
		}
		free(trahrhe_expressions);
	}

	trahrhe_context_free(context);
	trahrhe_options_free(options);

	return EXIT_SUCCESS;
}