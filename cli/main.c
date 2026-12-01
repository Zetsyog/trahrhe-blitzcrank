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
#include <time.h>

#include <isl/ctx.h>
#include <isl/map_type.h>
#include <isl/polynomial_type.h>
#include <isl/printer.h>
#include <isl/printer_type.h>
#include <isl/set.h>
#include <isl/version.h>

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
		isl_set_free(domain);
		isl_printer_free(p);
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
	}

	/* one expression per tiling level (or per dimension): print them once */
	fprintf(fp, "Trahrhe expressions:\n");
	if (options->use_dichotomy) {
		fprintf(fp, "(no trahrhe expressions when dichotomy is enabled)\n");
	} else {
		trahrhe_legacy_print_inverted_expr(fp, context, trahrhe_expressions,
										   trahrhe_expressions_len);
	}

	isl_set_free(domain);
	isl_printer_free(p);
}

int main(int argc, char **argv) {
	trahrhe_options_t *options = trahrhe_options_alloc();
	trahrhe_options_parse(options, argc, argv);

	TRAHRHE_LOG(options, "Starting trahrhe-blitzcrank cli %s\n",
				TRAHRHE_VERSION_STR);

	const char *isl_version_str = isl_version();
	TRAHRHE_LOG(options, "Using isl %s", isl_version_str);
	TRAHRHE_LOG(options, "Domain: %s\n", options->domain);
	TRAHRHE_LOG(options, "Print results: %s\n",
				options->print_results ? "enabled" : "disabled");
	TRAHRHE_LOG(options, "Dichotomy search: %s\n",
				options->use_dichotomy ? "enabled" : "disabled");
	TRAHRHE_LOG(options, "Tiling level: %ld\n", (long)options->tile_level);
	TRAHRHE_LOG(options, "Header generation: %s\n",
				options->gen_header ? options->header_path : "disabled");
	TRAHRHE_LOG(options, "Library debug messages: %s\n",
				options->verbose ? "enabled" : "disabled");

	/* Create trahrhe context */
	trahrhe_context_t *context = trahrhe_context_alloc();
	if (context == nullptr) {
		fprintf(stderr, "[trahrhe-cli] error: out of memory\n");
		trahrhe_options_free(options);
		return EXIT_FAILURE;
	}
	if (options->quiet) {
		trahrhe_context_set_verbosity(context, TRAHRHE_VERBOSITY_NONE);
	} else if (options->verbose) {
		trahrhe_context_set_verbosity(context, TRAHRHE_VERBOSITY_DEBUG);
	}

	trahrhe_context_set_tile_level(context, options->tile_level);
	trahrhe_context_use_dichotomy(context, options->use_dichotomy);
	trahrhe_context_set_gen_header_level(context, options->gen_header_level);

	/* Parse input domain */
	if (trahrhe_context_parse_input_domain(context, options->domain) != 0) {
		fprintf(stderr, "[trahrhe-cli] error: invalid domain: %s\n",
				options->domain);
		trahrhe_context_free(context);
		trahrhe_options_free(options);
		return EXIT_FAILURE;
	}

	size_t npolynomials = 0;
	isl_pw_qpolynomial **ehrhart_polynomials;
	size_t nranking = 0;
	isl_pw_qpolynomial **ranking_polynomials;

	char **trahrhe_expressions = nullptr;
	size_t trahrhe_expressions_len = 0;

	struct timespec start_time_spec = {0};
	struct timespec end_time_spec = {0};

	clock_gettime(CLOCK_MONOTONIC, &start_time_spec);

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
		TRAHRHE_LOG(options, "error: Failed to compute trahrhe expressions\n");
		trahrhe_context_free(context);
		trahrhe_options_free(options);
		return EXIT_FAILURE;
	}

	clock_gettime(CLOCK_MONOTONIC, &end_time_spec);
	double computation_time =
		(end_time_spec.tv_sec - start_time_spec.tv_sec) +
		(end_time_spec.tv_nsec - start_time_spec.tv_nsec) / 1e9;

	double codegen_time = 0.0;
	int exit_code = EXIT_SUCCESS;

	if (options->gen_header) {
		TRAHRHE_LOG(options, "generating header file \"%s\"...\n",
					options->header_path);
		FILE *header_file = fopen(options->header_path, "w");
		if (header_file == nullptr) {
			TRAHRHE_LOG(options, "error: Failed to open header file \"%s\"\n",
						options->header_path);
			exit_code = EXIT_FAILURE;
		} else {
			clock_gettime(CLOCK_MONOTONIC, &start_time_spec);
			int rc = trahrhe_generate_header(context, header_file,
											 trahrhe_expressions_len,
											 trahrhe_expressions);
			clock_gettime(CLOCK_MONOTONIC, &end_time_spec);
			codegen_time =
				(end_time_spec.tv_sec - start_time_spec.tv_sec) +
				(end_time_spec.tv_nsec - start_time_spec.tv_nsec) / 1e9;

			if (fclose(header_file) != 0 || rc != 0) {
				TRAHRHE_LOG(options, "error: Failed to generate header \"%s\"\n",
							options->header_path);
				exit_code = EXIT_FAILURE;
			}
		}
	}

	if (options->print_results) {
		trahrhe_print(options, context, TRAHRHE_OUTPUT_FILE,
					  trahrhe_expressions_len, trahrhe_expressions);
	}

	TRAHRHE_LOG(options, "computation time: %.5f seconds\n", computation_time);
	if (options->gen_header) {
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

	return exit_code;
}
