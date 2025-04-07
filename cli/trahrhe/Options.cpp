#include "Options.hpp"
#include <cstdlib>
#include <getopt.h>
#include <iostream>

namespace trahrhe {
namespace cli {

Options::Options()
	: domain(""), header_path(""), tile_level(0), print_results(false),
	  no_dichotomy(false), quiet(false) {}

Options::~Options() {}

void Options::parse(int argc, char **argv) {
	const char *optstring = "d:h:t:pnq";
	struct option longopts[] = {{"domain", required_argument, nullptr, 'd'},
								{"header", required_argument, nullptr, 'h'},
								{"tile-level", required_argument, nullptr, 't'},
								{"print-results", no_argument, nullptr, 'p'},
								{"no-dichotomy", no_argument, nullptr, 'n'},
								{"quiet", no_argument, nullptr, 'q'},
								{nullptr, 0, nullptr, 0}};

	int opt;
	while ((opt = getopt_long(argc, argv, optstring, longopts, nullptr)) !=
		   -1) {
		switch (opt) {
		case 'd':
			domain = optarg;
			break;
		case 'h':
			header_path = optarg;
			break;
		case 't':
			tile_level = std::atoi(optarg);
			break;
		case 'p':
			print_results = true;
			break;
		case 'n':
			no_dichotomy = true;
			break;
		case 'q':
			quiet = true;
			break;
		default:
			std::cerr << "Unknown option: " << opt << std::endl;
			std::exit(EXIT_FAILURE);
		}
	}
}

std::string Options::getDomain() const { return domain; }
std::string Options::getHeaderPath() const { return header_path; }
int Options::getTileLevel() const { return tile_level; }
bool Options::shouldPrintResults() const { return print_results; }
bool Options::isNoDichotomy() const { return no_dichotomy; }
bool Options::isQuiet() const { return quiet; }

} // namespace cli
} // namespace trahrhe