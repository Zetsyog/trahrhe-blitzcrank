#ifndef TRAHRHE_H
#define TRAHRHE_H

#include <isl/polynomial.h>
#include <isl/set.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

#define TRAHRHE_VERSION "6.0"

#define TRAHRHE_VERBOSITY_NONE 0
#define TRAHRHE_VERBOSITY_ERROR 1
#define TRAHRHE_VERBOSITY_WARNING 2
#define TRAHRHE_VERBOSITY_INFO 3
#define TRAHRHE_VERBOSITY_DEBUG 4
#define TRAHRHE_VERBOSITY_ALL 1000

#define TRAHRHE_VERBOSITY_DEFAULT TRAHRHE_VERBOSITY_ALL

typedef struct trahrhe_context trahrhe_context_t;

/**************************************************************************
 *                  	   Context functions
 ************************************************************************ */

/**
 * @brief Allocate a new trahrhe context.
 * @return Pointer to the allocated context.
 */
trahrhe_context_t *trahrhe_context_alloc();

/**
 * @brief Free the memory allocated for the trahrhe context.
 * @param context Pointer to the context to free.
 */
void trahrhe_context_free(trahrhe_context_t *context);

/**
 * @brief Set the verbosity level for the context.
 * @param context Pointer to the context.
 * @param verbosity Verbosity level (e.g., TRAHRHE_VERBOSITY_INFO).
 */
void trahrhe_context_set_verbosity(trahrhe_context_t *context, int verbosity);

/**
 * @brief Get the verbosity level of the context.
 * @param context Pointer to the context.
 * @return The verbosity level.
 */
int trahrhe_context_get_verbosity(trahrhe_context_t *context);

/**
 * @brief Set the tile level for the context.
 * @param context Pointer to the context.
 * @param level Tile level to set.
 */
void trahrhe_context_set_tile_level(trahrhe_context_t *context, size_t level);

/**
 * @brief Get the tile level of the context.
 * @param context Pointer to the context.
 * @return The tile level.
 */
size_t trahrhe_context_get_tile_level(trahrhe_context_t *context);

/**
 * @brief Enable or disable the use of dichotomy in the context.
 * @param context Pointer to the context.
 * @param use_dichotomy Boolean flag to enable or disable dichotomy.
 */
void trahrhe_context_set_use_dichotomy(trahrhe_context_t *context,
									   bool use_dichotomy);

/**
 * @brief Check if dichotomy is enabled in the context.
 * @param context Pointer to the context.
 * @return True if dichotomy is enabled, false otherwise.
 */
bool trahrhe_context_get_use_dichotomy(trahrhe_context_t *context);

/**
 * @brief Set the input domain for the context.
 * @param context Pointer to the context.
 * @param domain Pointer to the isl_set representing the input domain.
 */
void trahrhe_context_set_input_domain(trahrhe_context_t *context,
									  __isl_give isl_set *domain);

/**
 * @brief Get the input domain of the context.
 * @param context Pointer to the context.
 * @return Pointer to the isl_set representing the input domain.
 */
__isl_give isl_set *
trahrhe_context_get_input_domain(trahrhe_context_t *context);

/**
 * @brief Parse a domain string and set it as the input domain in the context.
 * @param context Pointer to the context.
 * @param domain_str String representing the domain in ISL format.
 */
void trahrhe_context_parse_input_domain(trahrhe_context_t *context,
										char *const domain_str);

/**
 * @brief Get the ISL context associated with the trahrhe context.
 * @param context Pointer to the context.
 * @return Pointer to the ISL context.
 */
__isl_keep isl_ctx *trahrhe_context_get_isl_ctx(trahrhe_context_t *context);

/**************************************************************************
 *                  	   Computation functions
 ************************************************************************ */

/**
 * @brief Get the Ehrhart polynomials computed for the context.
 * @param context Pointer to the context.
 * @return Array of pointers to isl_pw_qpolynomial representing the Ehrhart
 * polynomials.
 */
__isl_give isl_pw_qpolynomial **
trahrhe_get_ehrhart_polynomials(trahrhe_context_t *context, size_t *len);

/**
 * @brief Get the ranking polynomials computed for the context.
 * @param context Pointer to the context.
 * @return Array of pointers to isl_pw_qpolynomial representing the ranking
 * polynomials.
 */
__isl_give isl_pw_qpolynomial **
trahrhe_get_ranking_polynomials(trahrhe_context_t *context, size_t *len);

/**
 * @brief Compute the trahrhe expressions for the given context.
 * @param context Pointer to the context.
 * @param len Pointer to store the number of trahrhe expressions.
 * @return char ** Pointer to an array of char * to store the trahrhe
 * expressions.
 * @note The caller is responsible for freeing the polynomials array and its
 * elements.
 */
char **trahrhe_get_inverted_polynomials_expr(trahrhe_context_t *context,
											 size_t *len);

/**************************************************************************
 *                  	   Logging functions
 ************************************************************************ */
/**
 * @brief Log a message with a specific verbosity level.
 * @param context Pointer to the context.
 * @param level Verbosity level of the message.
 * @param format Format string for the message.
 * @param ... Additional arguments for the format string.
 */
void trahrhe_log(trahrhe_context_t *context, int level, const char *format,
				 ...);

/**
 * @brief Log an error message.
 * @param context Pointer to the context.
 * @param format Format string for the error message.
 * @param ... Additional arguments for the format string.
 */
void trahrhe_log_error(trahrhe_context_t *context, const char *format, ...);

/**
 * @brief Log a warning message.
 * @param context Pointer to the context.
 * @param format Format string for the warning message.
 * @param ... Additional arguments for the format string.
 */
void trahrhe_log_warning(trahrhe_context_t *context, const char *format, ...);

/**
 * @brief Log an informational message.
 * @param context Pointer to the context.
 * @param format Format string for the informational message.
 * @param ... Additional arguments for the format string.
 */
void trahrhe_log_info(trahrhe_context_t *context, const char *format, ...);

/**
 * @brief Log a debug message.
 * @param context Pointer to the context.
 * @param format Format string for the debug message.
 * @param ... Additional arguments for the format string.
 */
void trahrhe_log_debug(trahrhe_context_t *context, const char *format, ...);

#ifdef __cplusplus
}
#endif

#endif // TRAHRHE_H
