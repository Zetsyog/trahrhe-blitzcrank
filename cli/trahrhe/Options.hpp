#ifndef TRAHRHE_CLI_OPTION_H
#define TRAHRHE_CLI_OPTION_H

#include <string>
#include <vector>

namespace trahrhe {
namespace cli {

class Options {
  public:
	Options();
	~Options();

	// Parse options from argc and argv
	void parse(int argc, char **argv);

	// Getters for options
	std::string getDomain() const;
	std::string getHeaderPath() const;
	int getTileLevel() const;
	bool shouldPrintResults() const;
	bool isNoDichotomy() const;
	bool isQuiet() const;

  private:
	std::string domain;
	std::string header_path;
	int tile_level;
	bool print_results;
	bool no_dichotomy;
	bool quiet;
};

} // namespace cli
} // namespace trahrhe

#endif // TRAHRHE_CLI_OPTION_H