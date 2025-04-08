#include <getopt.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h> // For strdup

#include "options.h"

#define TRAHRHE_USAGE_OPTION(option, description)                              \
	fprintf(stderr, "\t%-30s%s", option, description)

void usage(const char *binary_name) {
	fprintf(stderr, "Usage: %s --domain <domain> [options]\n", binary_name);
	TRAHRHE_USAGE_OPTION(
		"-d, --domain <domain>",
		"Specify the domain using isl format (see isl documentation)\n");
	fprintf(stderr, "Options:\n");
	TRAHRHE_USAGE_OPTION("-t, --tile <level>",
						 "Specify the number of dimension to tile\n");
	TRAHRHE_USAGE_OPTION("-p, --print",
						 "Print the results in the standard output\n");
	TRAHRHE_USAGE_OPTION("-e, --header <path>",
						 "Generate a C header file at the given path\n");
	TRAHRHE_USAGE_OPTION(
		"-s, --no-dichotomy",
		"Do not use dichotomy search for inversed ranking computation\n");
	TRAHRHE_USAGE_OPTION("-q, --quiet, --silent", "Do not print anything\n");
	TRAHRHE_USAGE_OPTION("-v, --version",
						 "Display the version of the program\n");
	TRAHRHE_USAGE_OPTION("-h, --help", "Display this help message\n");
}

trahrhe_options_t *trahrhe_options_alloc() {
	trahrhe_options_t *options = malloc(sizeof(trahrhe_options_t));
	if (!options) {
		fprintf(stderr, "Failed to allocate memory for options\n");
		exit(EXIT_FAILURE);
	}
	options->domain = NULL;
	options->header_path = NULL;
	options->print_results = false;
	options->tile_level = 0;
	options->use_dichotomy = true; // default to using dichotomy
	options->quiet = false;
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
	const char *optstring = "d:h:t:pnq";
	struct option longopts[] = {{"domain", required_argument, NULL, 'd'},
								{"header", required_argument, NULL, 'h'},
								{"tile-level", required_argument, NULL, 't'},
								{"print-results", no_argument, NULL, 'p'},
								{"no-dichotomy", no_argument, NULL, 'n'},
								{"quiet", no_argument, NULL, 'q'},
								{NULL, 0, NULL, 0}};

	int opt;
	while ((opt = getopt_long(argc, argv, optstring, longopts, NULL)) != -1) {
		switch (opt) {
		case 'd':
			if (options->domain) {
				free(options->domain); // Free previously allocated memory
			}
			options->domain = strdup(optarg); // Duplicate the string
			break;
		case 'h':
			if (options->header_path) {
				free(options->header_path); // Free previously allocated memory
			}
			options->header_path = strdup(optarg); // Duplicate the string
			break;
		case 't':
			options->tile_level = atoi(optarg);
			break;
		case 'p':
			options->print_results = true;
			break;
		case 'n':
			options->use_dichotomy = false;
			break;
		case 'q':
			options->quiet = true;
			break;
		default:
			fprintf(stderr, "Unknown option: %c %s\n", opt, optarg);
			usage(argv[0]);
			exit(EXIT_FAILURE);
		}
	}

	if (options->domain == NULL) {
		fprintf(stderr, "Error: Domain is required\n");
		usage(argv[0]);
		exit(EXIT_FAILURE);
	}
	if (options->tile_level < 0) {
		fprintf(stderr, "Error: Tile level must be a non-negative integer\n");
		usage(argv[0]);
		exit(EXIT_FAILURE);
	}
}
