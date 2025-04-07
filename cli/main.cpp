#include <iostream>
#include <memory>

#include <isl/set.h>

#include <trahrhe/trahrhe.hpp>

#include <trahrhe/Options.hpp>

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
	TRAHRHE_USAGE_OPTION("-p, --print", "Print the results\n");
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

int main(int argc, char **argv) {

	trahrhe::cli::Options *options = new trahrhe::cli::Options();

	options->parse(argc, argv);
	trahrhe::TrahrheSolver *solver = new trahrhe::TrahrheSolver();
	solver->setVerbosity(options->isQuiet() ? TRAHRHE_VERBOSITY_NONE
											: TRAHRHE_VERBOSITY_ALL);

	if (options->getDomain().empty()) {
		solver->log(TRAHRHE_VERBOSITY_ERROR, "You must specify a domain.");
		usage(argv[0]);
		return EXIT_FAILURE;
	}
	solver->setTileLevel(options->getTileLevel());

	// parse domain
	isl_set *set = isl_set_read_from_str(solver->getIslContext(),
										 options->getDomain().c_str());
	if (set == NULL) {
		solver->log(TRAHRHE_VERBOSITY_ERROR, "Failed to parse domain");
		return EXIT_FAILURE;
	}
	solver->setDomain(set);

	delete options;

	solver->log(TRAHRHE_VERBOSITY_INFO, "Starting computation...");
	solver->compute();
	solver->log(TRAHRHE_VERBOSITY_INFO, "Computation done.");

	delete solver;

	return EXIT_SUCCESS;
}