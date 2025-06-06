#ifndef TRAHRHE_INTERNAL_H
#define TRAHRHE_INTERNAL_H

#include "isl/polynomial_type.h"
#include <stdbool.h>
#include <stddef.h>
#include <stdio.h>

#include <isl/ctx.h>
#include <isl/polynomial.h>
#include <isl/set.h>

#ifdef __cplusplus
extern "C" {
#endif

#define TRAHRHE_LOG_FILE stderr

#define TRAHRHE_LOG_ERROR(context, ...)                                        \
	do {                                                                       \
		if (context->verbosity >= TRAHRHE_VERBOSITY_ERROR) {                   \
			fprintf(TRAHRHE_LOG_FILE, "[trahrhe] ERROR: " __VA_ARGS__);        \
			fprintf(TRAHRHE_LOG_FILE, "\n");                                   \
		}                                                                      \
	} while (0)
#define TRAHRHE_LOG_WARN(context, ...)                                         \
	do {                                                                       \
		if (context->verbosity >= TRAHRHE_VERBOSITY_WARNING) {                 \
			fprintf(TRAHRHE_LOG_FILE, "[trahrhe]  WARN: " __VA_ARGS__);        \
		}                                                                      \
	} while (0)
#define TRAHRHE_LOG_INFO(context, ...)                                         \
	do {                                                                       \
		if (context->verbosity >= TRAHRHE_VERBOSITY_INFO) {                    \
			fprintf(TRAHRHE_LOG_FILE, "[trahrhe]  INFO: " __VA_ARGS__);        \
		}                                                                      \
	} while (0)
#define TRAHRHE_LOG_DEBUG(context, ...)                                        \
	do {                                                                       \
		if (context->verbosity >= TRAHRHE_VERBOSITY_DEBUG) {                   \
			fprintf(TRAHRHE_LOG_FILE, "[trahrhe] DEBUG: " __VA_ARGS__);        \
		}                                                                      \
	} while (0)

#define TRAHRHE_MODE_MIN 0
#define TRAHRHE_MODE_MAX 1

#define DEBUG 0

#define _LOG_DEBUG(...)                                                        \
	do {                                                                       \
		if (DEBUG)                                                             \
			fprintf(stderr, __VA_ARGS__);                                      \
	} while (0)

struct trahrhe_context {
	// Input parameters
	int verbosity;
	size_t tile_level;
	bool use_dichotomy;
	isl_ctx *isl_context;
	isl_set *input_domain;

	/* Computed results */
	/**
	 * @brief Array of tiling sets.
	 * The number of sets is equal to the tile_level.
	 * The first set is the input domain.
	 * The following sets are the result of the tiling transformation.
	 * The sets are stored in the order of the tiling level.
	 */
	isl_set **tiling_set_list;
	/**
	 * @brief Array of Ehrhart piecewise quasi polynomials.
	 * Ehrhart polynomials compute the number of integer points in a dilated
	 * polytope.
	 * There is at least one polynomial for the input domain
	 * If tile_level more than 1, there will be tile_level polynomials
	 * The index 0 is always the same, i.e. the polynomial for the entire
	 * input domain.
	 * The following polynomials will take into account the tiling parameters
	 */
	isl_pw_qpolynomial **ehrhart_polynomials;
	/**
	 * @brief Array of ranking piecewise quasi polynomials.
	 * Ranking polynomials compute the rank of a given point in a dilated
	 * polytope.
	 * There is at least one polynomial for the input domain
	 * If tile_level more than 1, there will be tile_level polynomials
	 * The index 0 is always the same, i.e. the polynomial for the entire
	 * input domain.
	 * The following polynomials will take into account the tiling parameters
	 */
	isl_pw_qpolynomial **ranking_polynomials;
	isl_pw_qpolynomial **pcmin;
	isl_pw_qpolynomial **pcmax;

	/**
	 * @brief Number of Ehrhart polynomials.
	 * Basically the size of the arrays tiling_set_list, ehrhart_polynomials,
	 * ranking_polynomials, pcmin and pcmax.
	 * Should be equal to max(1, tile_level)
	 */
	size_t npolynomials;
};

typedef struct trahrhe_context trahrhe_context_t;

void trahrhe_compute_tiling_set(trahrhe_context_t *context);

__isl_keep isl_set **trahrhe_get_tiling_set_list(trahrhe_context_t *context,
												 size_t *len);

/**
 * @brief Compute the Ehrhart polynomial for the input domain in the context.
 * @param context Pointer to the context.
 */
void trahrhe_compute_ehrhart_polynomial(trahrhe_context_t *context);

/**
 * @brief Compute the ranking polynomials for the input domain in the context.
 * @param context Pointer to the context.
 */
void trahrhe_compute_ranking_polynomials(trahrhe_context_t *context);

/**
 * @brief Compute the piecewise minimum and maximum for the context.
 * @param context Pointer to the context.
 * @param pcmin Pointer to store the piecewise minimum polynomial.
 * @param pcmax Pointer to store the piecewise maximum polynomial.
 */
void trahrhe_compute_pcminmax_polynomials(trahrhe_context_t *context);

__isl_keep isl_pw_qpolynomial **
trahrhe_get_pcmin_polynomials(trahrhe_context_t *context, size_t *len);

__isl_keep isl_pw_qpolynomial **
trahrhe_get_pcmax_polynomials(trahrhe_context_t *context, size_t *len);

/**
 * @brief return whether the string contains only blank characters
 * @param str The string to check
 * @return true if the string is blank, false otherwise
 * @note empty string or null string are considered blank
 */
bool trahrhe_is_str_blank(const char *str);

/**
 * @brief decompose a piecewise quasi polynomial into its chambers
 * TODO: more details about the decomposition
 *
 * @param context Pointer to the trahrhe context
 * @param pwqp The piecewise quasi polynomial to decompose
 * @param tiling_level The tiling level to consider for the decomposition
 * @return A new piecewise quasi polynomial representing the decomposition
 */
__isl_give isl_pw_qpolynomial *
trahrhe_pw_qp_chamber_decomposition(trahrhe_context_t *context,
									__isl_take isl_pw_qpolynomial *pwqp,
									isl_size tiling_level);

#ifdef __cplusplus
} // extern "C"
#endif

#endif // TRAHRHE_INTERNAL_H