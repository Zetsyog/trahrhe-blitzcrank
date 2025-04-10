#ifndef TRAHRHE_INTERNAL_H
#define TRAHRHE_INTERNAL_H

#include <stdbool.h>
#include <stdio.h>

#include <isl/ctx.h>
#include <isl/polynomial.h>
#include <isl/set.h>

#define TRAHRHE_LOG_FILE stderr

#define TRAHRHE_LOG_ERROR(context, ...)                                        \
	do {                                                                       \
		if (context->verbosity >= TRAHRHE_VERBOSITY_ERROR) {                   \
			fprintf(TRAHRHE_LOG_FILE, "[trahrhe] ERROR: " __VA_ARGS__);        \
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

struct trahrhe_context {
	// Input parameters
	int verbosity;
	size_t tile_level;
	bool use_dichotomy;
	isl_ctx *isl_context;
	isl_set *input_domain;

	// Computed results
	isl_set **tiling_set_list;
	isl_pw_qpolynomial **ehrhart_polynomials;
	isl_pw_qpolynomial **ranking_polynomials;
	size_t npolynomials;
	size_t nranking;
};

typedef struct trahrhe_context trahrhe_context_t;

void trahrhe_compute_tiling_set(trahrhe_context_t *context);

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
void trahrhe_compute_pcminmax(trahrhe_context_t *context,
							  __isl_give isl_pw_qpolynomial **pcmin,
							  __isl_give isl_pw_qpolynomial **pcmax);

#endif // TRAHRHE_INTERNAL_H