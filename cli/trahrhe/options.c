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
#endif /* nullptr */
#endif /* __STDC_VERSION__ */

#include <errno.h>
#include <getopt.h>
#include <limits.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <trahrhe/version.h>

#include "options.h"

#define TRAHRHE_USAGE_OPTION(option, description)                              \
	fprintf(stderr, "\t%-35s%s", option, description)

/** @brief getopt value of long options without a short form */
#define TRAHRHE_OPT_GEN_HEADER_LEVEL 1000
#define TRAHRHE_OPT_VERSION 1001

/**
 * @brief Parse a whole decimal number in [min, max].
 * @param str The string to parse.
 * @param min Smallest accepted value.
 * @param max Largest accepted value.
 * @param out Set to the value on success, unchanged on error.
 * @return true on success, false if str is not a number in [min, max].
 */
static bool parse_long(const char *str, long min, long max, long *out) {
	if (str == nullptr || *str == '\0') {
		return false;
	}
	char *endptr = nullptr;
	errno = 0; /* strtol only sets errno on error */
	long value = strtol(str, &endptr, 10);
	if (errno != 0 || *endptr != '\0' || value < min || value > max) {
		return false;
	}
	*out = value;
	return true;
}

void usage(const char *binary_name) {
	fprintf(stderr, "Usage: %s --domain <domain> [options]\n", binary_name);
	TRAHRHE_USAGE_OPTION("-d, --domain <domain>",
						 "Specify the domain using isl format (see isl "
						 "documentation) (required)\n");
	fprintf(stderr, "Options:\n");
	TRAHRHE_USAGE_OPTION("-t, --tile, --tile-level <level>",
						 "Specify the number of dimension to tile\n");
	TRAHRHE_USAGE_OPTION("-p, --print-results",
						 "Print the results in the standard output\n");
	TRAHRHE_USAGE_OPTION("-g, --gen-header", "Generate a C header file\n");
	TRAHRHE_USAGE_OPTION("-o, --output <file>",
						 "Specify the output file for the header\n");
	TRAHRHE_USAGE_OPTION("--gen-header-level <level>",
						 "Only generate the functions of one tiling level "
						 "(-1: all levels, default)\n");
	TRAHRHE_USAGE_OPTION("-n, --no-dichotomy",
						 "Use closed forms of the inverted ranking polynomials "
						 "(the dichotomic search remains the fallback)\n");
	TRAHRHE_USAGE_OPTION("-q, --quiet, --silent", "Do not print anything\n");
	TRAHRHE_USAGE_OPTION("-v, --verbose",
						 "Also print the debug messages of the library\n");
	TRAHRHE_USAGE_OPTION("--version", "Display the version of the program\n");
	TRAHRHE_USAGE_OPTION("-h, --help", "Display this help message\n");
}

trahrhe_options_t *trahrhe_options_alloc(void) {
	trahrhe_options_t *options = malloc(sizeof(trahrhe_options_t));
	if (!options) {
		fprintf(stderr, "Failed to allocate memory for options\n");
		exit(EXIT_FAILURE);
	}
	options->domain = nullptr;
	options->header_path = strdup("trahrhe-header.h");
	options->gen_header = false;
	options->print_results = false;
	options->tile_level = 0;
	options->use_dichotomy = true; /* default to using dichotomy */
	options->quiet = false;
	options->verbose = false;
	options->gen_header_level = -1; /* default to all header generation */
	return options;
}

void trahrhe_options_free(trahrhe_options_t *options) {
	if (options) {
		if (options->domain) {
			free(options->domain);
		}
		if (options->header_path) {
			free(options->header_path);
		}
		free(options);
	}
}

void trahrhe_options_parse(trahrhe_options_t *options, int argc, char **argv) {
	const char *optstring = "hpnqvgo:d:t:";
	struct option longopts[] = {{"domain", required_argument, nullptr, 'd'},
								{"output", required_argument, nullptr, 'o'},
								{"tile", required_argument, nullptr, 't'},
								{"tile-level", required_argument, nullptr, 't'},
								{"print-results", no_argument, nullptr, 'p'},
								{"gen-header", no_argument, nullptr, 'g'},
								{"no-dichotomy", no_argument, nullptr, 'n'},
								{"quiet", no_argument, nullptr, 'q'},
								{"silent", no_argument, nullptr, 'q'},
								{"help", no_argument, nullptr, 'h'},
								{"verbose", no_argument, nullptr, 'v'},
								{"version", no_argument, nullptr, TRAHRHE_OPT_VERSION},
								{"gen-header-level", required_argument, nullptr,
								 TRAHRHE_OPT_GEN_HEADER_LEVEL},
								{nullptr, 0, nullptr, 0}};

	int opt;
	int option_index = 0;
	while (1) {
		opt = getopt_long(argc, argv, optstring, longopts, &option_index);
		if (opt == -1) {
			break; /* No more options */
		}
		switch (opt) {
		case TRAHRHE_OPT_GEN_HEADER_LEVEL: {
			long level = 0;
			if (!parse_long(optarg, -1, INT_MAX, &level)) {
				fprintf(stderr,
						"Error: could not parse header generation level. "
						"'%s' is not a valid number >= -1\n",
						optarg);
				usage(argv[0]);
				exit(EXIT_FAILURE);
			}
			options->gen_header_level = (int)level;
			break;
		}
		case 'd':
			if (options->domain) {
				free(options->domain); /* Free previously allocated memory */
			}
			if (strstr(optarg, "%") != nullptr) {
				fprintf(
					stderr,
					"Error: modulo constraints yielding non unitary lattices "
					"of integer points are not (yet) handled. Depending on "
					"your target usage of the trahrhe-generated functions, "
					"such modulo constraints may be useless. In this case, "
					"please remove the modulo constraints and relaunch the "
					"program. Program exited.\n");
				exit(EXIT_FAILURE);
			}
			options->domain = strdup(optarg); /* Duplicate the string */
			break;
		case 'g':
			options->gen_header = true;
			break;
		case 'o':
			if (options->header_path) {
				/* Free previously allocated memory */
				free(options->header_path);
			}
			options->header_path = strdup(optarg); /* Duplicate the string */
			break;
		case 't': {
			/* negative values are parsed here and rejected after the loop */
			if (!parse_long(optarg, LONG_MIN, LONG_MAX, &options->tile_level)) {
				fprintf(stderr,
						"Error: could not parse tile level. '%s' is not a "
						"valid number\n",
						optarg);
				usage(argv[0]);
				exit(EXIT_FAILURE);
			}
			break;
		}
		case 'p':
			options->print_results = true;
			break;
		case 'n':
			options->use_dichotomy = false;
			break;
		case 'q':
			options->quiet = true;
			break;
		case 'v':
			options->verbose = true;
			break;
		case TRAHRHE_OPT_VERSION:
			printf("trahrhe %s\n", TRAHRHE_VERSION_STR);
			exit(EXIT_SUCCESS);
		case 'h':
			usage(argv[0]);
			exit(EXIT_SUCCESS);
		case '?':
			/* getopt_long already printed an error message. */
			usage(argv[0]);
			exit(EXIT_FAILURE);
		default:
			usage(argv[0]);
			exit(EXIT_FAILURE);
		}
	}

	if (options->domain == nullptr) {
		fprintf(stderr, "Error: Domain is required\n");
		usage(argv[0]);
		exit(EXIT_FAILURE);
	}
	if (options->header_path == nullptr) {
		fprintf(stderr, "Error: Header path is required\n");
		usage(argv[0]);
		exit(EXIT_FAILURE);
	}

	if (options->tile_level < 0) {
		fprintf(stderr, "Error: Tile level must be a non-negative integer\n");
		usage(argv[0]);
		exit(EXIT_FAILURE);
	}
	if (optind != argc) {
		fprintf(stderr, "Error: Extra arguments provided\n");
		usage(argv[0]);
		exit(EXIT_FAILURE);
	}
}
