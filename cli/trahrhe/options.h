#ifndef TRAHRHE_CLI_OPTION_H
#define TRAHRHE_CLI_OPTION_H

#ifdef __cplusplus
extern "C" {
#endif

#include <stdbool.h>

struct trahrhe_options {
	char *domain;
	char *header_path;
	long tile_level;
	int gen_header_level;
	bool gen_header;
	bool use_dichotomy;
	bool quiet;
	bool verbose;
	bool print_results;
};
typedef struct trahrhe_options trahrhe_options_t;

/**
 * @brief Allocate memory for the options structure.
 * @return Pointer to the allocated options structure.
 */
trahrhe_options_t *trahrhe_options_alloc(void);

/**
 * @brief Free the memory allocated for the options structure.
 * @param options Pointer to the options structure to free.
 */
void trahrhe_options_free(trahrhe_options_t *options);

/**
 * @brief Parse command line arguments and fill the options structure.
 * @param options Pointer to the options structure to fill.
 * @param argc Number of arguments, as given to main().
 * @param argv Arguments, as given to main().
 */
void trahrhe_options_parse(trahrhe_options_t *options, int argc, char **argv);

#ifdef __cplusplus
}
#endif

#endif /* TRAHRHE_CLI_OPTION_H */
