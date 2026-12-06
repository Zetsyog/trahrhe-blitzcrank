#ifndef TRAHRHE_H
#define TRAHRHE_H

#include <stddef.h>
#include <stdio.h>
#ifndef __cplusplus
#include <stdbool.h>
#endif

#include <isl/ctx.h>
#include <isl/polynomial.h>
#include <isl/set.h>

#ifdef __cplusplus
extern "C" {
#endif

/* TRAHRHE_VERSION_MAJOR/MINOR/PATCH and TRAHRHE_VERSION_STR, generated from
 * the version of the CMake project */
#include <trahrhe/version.h>

typedef enum {
	TRAHRHE_VERBOSITY_NONE = 0,
	TRAHRHE_VERBOSITY_ERROR = 1,
	TRAHRHE_VERBOSITY_WARNING = 2,
	TRAHRHE_VERBOSITY_INFO = 3,
	TRAHRHE_VERBOSITY_DEBUG = 4,
	TRAHRHE_VERBOSITY_ALL = 1000
} trahrhe_verbosity_t;

/**
 * @brief errors and warnings only: the library is silent unless something is
 * wrong
 */
#define TRAHRHE_VERBOSITY_DEFAULT TRAHRHE_VERBOSITY_WARNING

typedef struct trahrhe_context trahrhe_context_t;

/**
 * @brief closed forms of the inverted ranking polynomials, see
 * trahrhe_get_inverted_polynomials_expr()
 */
typedef struct trahrhe_expr_list trahrhe_expr_list_t;
typedef struct trahrhe_expr trahrhe_expr_t;
typedef struct trahrhe_expr_piece trahrhe_expr_piece_t;

/**************************************************************************
 *                  	   Context functions
 ************************************************************************ */

/*
 * Error handling: functions report errors through their return value (NULL,
 * -1) and log them according to the verbosity of the context. Like isl, the
 * library only terminates the program when memory allocation fails.
 */

/**
 * @brief Allocate a new trahrhe context.
 * @return Pointer to the allocated context, NULL if out of memory.
 */
trahrhe_context_t *trahrhe_context_alloc(void);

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
 * Changing it discards the results already computed.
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
 * Changing it discards the results already computed.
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
 * Discards the results computed for the previous domain.
 * @param context Pointer to the context.
 * @param domain Pointer to the isl_set representing the input domain. The
 * context takes ownership of it. It must belong to the isl_ctx returned by
 * trahrhe_context_get_isl_ctx().
 */
void trahrhe_context_set_input_domain(trahrhe_context_t *context,
									  __isl_take isl_set *domain);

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
 * @return 0 on success, -1 if the string could not be parsed (the previous
 * input domain, if any, is kept).
 */
int trahrhe_context_parse_input_domain(trahrhe_context_t *context,
									   const char *domain_str);

/**
 * @brief Get the ISL context associated with the trahrhe context.
 * @param context Pointer to the context.
 * @return Pointer to the ISL context.
 */
__isl_keep isl_ctx *trahrhe_context_get_isl_ctx(trahrhe_context_t *context);

/**
 * @brief Restrict header generation to a single tiling level.
 * Only applies when the tile level is at least 1: without tiling, every
 * function is generated whatever its value.
 * @param context Pointer to the context.
 * @param gen_header_level -1 (default) generates the functions of every
 * level, 0 only those of the outermost level, n in [1, tile level - 1] only
 * those of tiling level n. A value greater than the number of dimensions
 * makes trahrhe_generate_header() fail.
 */
void trahrhe_context_set_gen_header_level(trahrhe_context_t *context,
										  int gen_header_level);

/**
 * @brief Get the header generation level of the context.
 * @param context Pointer to the context.
 * @return The level set with trahrhe_context_set_gen_header_level() (-1 by
 * default).
 */
int trahrhe_context_get_gen_header_level(trahrhe_context_t *context);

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
 * polynomials, or NULL on error (no input domain, tile level greater than the
 * number of dimensions, ...). *len is 0 on error.
 * @note The polynomial array and its content should not be freed by the caller
 */
__isl_keep isl_pw_qpolynomial **
trahrhe_get_ehrhart_polynomials(trahrhe_context_t *context, size_t *len);

/**
 * @brief Get the ranking polynomials computed for the context.
 * @param[in] context Pointer to the context.
 * @param[out] len Pointer to store the number of ranking polynomials.
 * @return Array of pointers to isl_pw_qpolynomial representing the ranking
 * polynomials, or NULL on error. *len is 0 on error.
 * @note The polynomial array and its content should not be freed by the caller
 */
__isl_keep isl_pw_qpolynomial **
trahrhe_get_ranking_polynomials(trahrhe_context_t *context, size_t *len);

/**
 * @brief Compute the trahrhe expressions (closed forms of the inverted
 * ranking polynomials) for the given context.
 * The list has one entry per dimension. Without tiling, entry i inverts
 * dimension i. With tiling, entry i (i < tile level) inverts tiling level i.
 * An entry is NULL when it has no closed form (dichotomy enabled): the
 * dichotomic search is generated instead.
 * @param context Pointer to the context.
 * @return The list of expressions, or NULL on error. The caller frees it
 * with trahrhe_expr_list_free(), before freeing the context: its isl
 * objects belong to the isl_ctx of the context.
 */
trahrhe_expr_list_t *
trahrhe_get_inverted_polynomials_expr(trahrhe_context_t *context);

/**
 * @brief Free a list of trahrhe expressions. Must be called before the
 * context that computed it is freed. NULL is accepted.
 * @param list The list to free.
 */
void trahrhe_expr_list_free(trahrhe_expr_list_t *list);

/**
 * @brief Number of entries in the list.
 * @param list The list.
 * @return The number of entries, 0 if list is NULL.
 */
size_t trahrhe_expr_list_size(const trahrhe_expr_list_t *list);

/**
 * @brief Entry i of the list.
 * @param list The list.
 * @param i Index of the entry.
 * @return The expression, owned by the list, or NULL if the entry has no
 * closed form, i is out of range or list is NULL.
 */
const trahrhe_expr_t *trahrhe_expr_list_get(const trahrhe_expr_list_t *list,
											size_t i);

/**
 * @brief Number of pieces (cases) of an expression.
 * @param expr The expression.
 * @return The number of pieces, 0 if expr is NULL.
 */
size_t trahrhe_expr_n_piece(const trahrhe_expr_t *expr);

/**
 * @brief Piece i of an expression.
 * A piece applies when rank_min <= pc <= rank_max and the parameters belong
 * to its domain. Its value then gives the main variable, and the piece is
 * used if the result belongs to its check set.
 * @param expr The expression.
 * @param i Index of the piece.
 * @return The piece, owned by the expression, or NULL if i is out of range
 * or expr is NULL.
 */
const trahrhe_expr_piece_t *trahrhe_expr_get_piece(const trahrhe_expr_t *expr,
												   size_t i);

/**
 * @brief Lower rank bound of a piece: the ranking polynomial at the lexmin
 * of the piece.
 * @param piece The piece.
 * @return A copy, to be freed by the caller, or NULL if piece is NULL.
 */
__isl_give isl_pw_qpolynomial *
trahrhe_expr_piece_get_rank_min(const trahrhe_expr_piece_t *piece);

/**
 * @brief Upper rank bound of a piece: the ranking polynomial at the lexmax
 * of the piece.
 * @param piece The piece.
 * @return A copy, to be freed by the caller, or NULL if piece is NULL.
 */
__isl_give isl_pw_qpolynomial *
trahrhe_expr_piece_get_rank_max(const trahrhe_expr_piece_t *piece);

/**
 * @brief Constraints on the parameters (and outer variables) of a piece.
 * @param piece The piece.
 * @return A copy, to be freed by the caller, or NULL if piece is NULL.
 */
__isl_give isl_set *
trahrhe_expr_piece_get_domain(const trahrhe_expr_piece_t *piece);

/**
 * @brief Constraints a value computed by the piece must satisfy (the domain
 * constraints, including the main variable).
 * @param piece The piece.
 * @return A copy, to be freed by the caller, or NULL if piece is NULL.
 */
__isl_give isl_set *
trahrhe_expr_piece_get_check(const trahrhe_expr_piece_t *piece);

/**
 * @brief Value of the main variable when it is constant on the piece, as a C
 * expression.
 * @param piece The piece.
 * @return A string owned by the piece, or NULL if piece is NULL or if the
 * main variable is given by a polynomial (see
 * trahrhe_expr_piece_get_degree()).
 */
const char *trahrhe_expr_piece_get_value(const trahrhe_expr_piece_t *piece);

/**
 * @brief Degree of the polynomial whose roots give the main variable: on the
 * piece, the main variable is the floor of a real root x of
 * sum(coeff_k * x^k, k = 0..degree) = pc.
 * @param piece The piece.
 * @return The degree (>= 1), 0 for a piece of constant value
 * (trahrhe_expr_piece_get_value()), or -1 if piece is NULL.
 */
int trahrhe_expr_piece_get_degree(const trahrhe_expr_piece_t *piece);

/**
 * @brief Coefficient k (of x^k) of the polynomial of a piece, as a C
 * expression of type long double.
 * @param piece The piece.
 * @param k Exponent of x.
 * @return A string owned by the piece, or NULL if piece is NULL, of constant
 * value, or if k is not in [0, degree].
 */
const char *trahrhe_expr_piece_get_coeff(const trahrhe_expr_piece_t *piece,
										 int k);

/**************************************************************************
 *                        Codegen functions
 ************************************************************************ */
/**
 * @brief Generate a C header file that contains all the trahrhe computations
 * @param context Pointer to the context.
 * @param fp Stream the header is written to.
 * @param trahrhe_expressions Expressions returned by
 * trahrhe_get_inverted_polynomials_expr() for this context. They are not
 * modified: the header can be generated several times.
 * @return 0 on success, -1 on error.
 */
int trahrhe_generate_header(trahrhe_context_t *context, FILE *const fp,
							const trahrhe_expr_list_t *trahrhe_expressions);

/**
 * @brief Generate a C header with the largest cross-section of the slices of
 * the input domain.
 *
 * Dim 0 (x1) is cut into slices of width t aligned on min(x1): slice b holds
 * min(x1) + b*t <= x1 < min(x1) + (b+1)*t. The header defines
 * `<name>(params..., long b, long t)`, the largest number of points of slice
 * b with c <= x2 < c + t over every c (x2 is dim 1), and the helper
 * `<name>_count(params..., long s, long t, long c)`. The maximum is exact (a
 * loop over c), and t is an argument: the header holds for every t.
 * Independent of the tile level and of the trahrhe expressions.
 * @param context Pointer to the context. The input domain must have at least
 * 2 dimensions, with bounded dims 0 and 1.
 * @param fp Stream the header is written to.
 * @param name Name of the generated function (a C identifier).
 * @return 0 on success, -1 on error.
 */
int trahrhe_generate_maxcut_header(trahrhe_context_t *context, FILE *const fp,
								   const char *name);

/**************************************************************************
 *                        Printing functions
 *
 * Human-readable output, as printed by the CLI's -p option. The format may
 * change between versions: do not parse it.
 ************************************************************************ */

/** @brief Kind of polynomial printed by trahrhe_print_polynomial() */
typedef enum {
	TRAHRHE_POLYNOMIAL_EHRHART = 0,
	TRAHRHE_POLYNOMIAL_RANKING = 1
} trahrhe_polynomial_type_t;

/**
 * @brief Print each piece of a polynomial (validity domain and expression).
 * @param fp Stream to print to.
 * @param pwqp Polynomial to print, for example an entry of
 * trahrhe_get_ehrhart_polynomials(). It is not freed.
 * @param type Selects the titles (Ehrhart or ranking).
 * @return 0 on success, -1 if an argument is NULL, type is unknown or the
 * stream has an error.
 */
int trahrhe_print_polynomial(FILE *fp, __isl_keep isl_pw_qpolynomial *pwqp,
							 trahrhe_polynomial_type_t type);

/**
 * @brief Print a list of trahrhe expressions, one section per dimension.
 * @param context Context the list was computed with.
 * @param fp Stream to print to.
 * @param list List returned by trahrhe_get_inverted_polynomials_expr().
 * @return 0 on success, -1 if an argument is NULL, the context has no input
 * domain, the list does not match it or the stream has an error.
 */
int trahrhe_print_expr_list(trahrhe_context_t *context, FILE *fp,
							const trahrhe_expr_list_t *list);

#ifdef __cplusplus
}
#endif

#endif /* TRAHRHE_H */
