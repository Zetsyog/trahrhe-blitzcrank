#ifndef TRAHRHE_H
#define TRAHRHE_H

#include <isl/ctx.h>
#include <isl/polynomial.h>
#include <isl/set.h>

#ifdef __cplusplus
extern "C" {
#endif

#define TRAHRHE_VERSION_MAJOR 6
#define TRAHRHE_VERSION_MINOR 0
#define TRAHRHE_VERSION_STR "6.0"

typedef enum {
	TRAHRHE_VERBOSITY_NONE = 0,
	TRAHRHE_VERBOSITY_ERROR = 1,
	TRAHRHE_VERBOSITY_WARNING = 2,
	TRAHRHE_VERBOSITY_INFO = 3,
	TRAHRHE_VERBOSITY_DEBUG = 4,
	TRAHRHE_VERBOSITY_ALL = 1000
} trahrhe_verbosity_t;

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
void trahrhe_context_use_dichotomy(trahrhe_context_t *context,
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

/**
 * @brief Set the level for header generation.
 * The level for header generation determines which function will be generated
 * in the header file. If the level is set to -1, functions for all dimensions
 * will be generated. Else only the function for the specified dimension will be
 * generated.
 * @param context Pointer to the context.
 * @param gen_header_level The level for header generation.
 */
void trahrhe_context_set_gen_header_level(trahrhe_context_t *context,
										  int gen_header_level);

/**************************************************************************
 *                  	   Computation functions
 ************************************************************************ */

/**
 * @brief Get the Ehrhart polynomials computed for the context.
 * This function computes the Ehrhart polynomials for the given context
 * if necessary and the returns them.
 * This means that the first call to this function will be slower than the
 * subsequent calls. If the context input domain changes, the function
 * will recompute the Ehrhart polynomials.
 *
 * @param[in] context Pointer to the context.
 * @param[out] len Pointer to store the number of Ehrhart polynomials.
 * @return Array of pointers to isl_pw_qpolynomial representing the Ehrhart
 * polynomials.
 * @note The polynomial array and its content should not be freed by the caller
 */
__isl_keep isl_pw_qpolynomial **
trahrhe_get_ehrhart_polynomials(trahrhe_context_t *context, size_t *len);

/**
 * @brief Get the ranking polynomials computed for the context.
 * @param[in] context Pointer to the context.
 * @param[out] len Pointer to store the number of ranking polynomials.
 * @return Array of pointers to isl_pw_qpolynomial representing the ranking
 * polynomials.
 * @note The polynomial array and its content should not be freed by the caller
 */
__isl_keep isl_pw_qpolynomial **
trahrhe_get_ranking_polynomials(trahrhe_context_t *context, size_t *len);

/**
 * @brief Compute the trahrhe expressions for the given context.
 * @param context Pointer to the context.
 * @param[out] len Pointer to store the number of trahrhe expressions.
 * @return char ** Pointer to an array of char * to store the trahrhe
 * expressions.
 * @note The caller is responsible for freeing the polynomials array and its
 * elements.
 */
char **trahrhe_get_inverted_polynomials_expr(trahrhe_context_t *context,
											 size_t *len);

/**************************************************************************
 *                        Codegen functions
 ************************************************************************ */
/**
 * @brief Generate a C header file that contains all the trahrhe computations
 */
void trahrhe_generate_header(trahrhe_context_t *context,
							 FILE *const output_path,
							 size_t ntrahrhe_expressions,
							 char **trahrhe_expressions);

/**************************************************************************
 *                        Printing functions
 ************************************************************************ */
#define TRAHRHE_LEGACY_POLYNOMIAL_TYPE_EHRHART 0
#define TRAHRHE_LEGACY_POLYNOMIAL_TYPE_RANKING 1
void trahrhe_legacy_print_pw_qpolynomial(FILE *fp, isl_pw_qpolynomial *pwqp,
										 int polynomial_type);

void trahrhe_legacy_print_inverted_expr(FILE *fp, trahrhe_context_t *ctx,
										char **trahrhe_expressions,
										size_t nexpr);

#ifdef __cplusplus
}
#endif

#endif // TRAHRHE_H
