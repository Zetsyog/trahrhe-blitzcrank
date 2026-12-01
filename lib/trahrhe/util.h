#ifndef TRAHRHE_UTIL_H
#define TRAHRHE_UTIL_H

#include <stddef.h>

/**
 * status codes for Maxima context operations.
 * MAXIMA_STATUS_OK indicates success
 * MAXIMA_STATUS_ERROR indicates an error.
 */
typedef enum { MAXIMA_STATUS_OK = 0, MAXIMA_STATUS_ERROR = 1 } maxima_status_t;

/* Initial size of the buffer containing the bash command to run Maxima. */
#define MAXIMA_CMD_BUFFER_SIZE 4096

/* Initital size of the string that will hold the maxima command output */
#define MAXIMA_OUTPUT_STRING_SIZE 4096

/* Size of the buffer used to retrieve the maxima command output */
#define MAXIMA_OUTPUT_BUFFER_SIZE 2048

/**
 * @struct maxima_ctx
 * @brief Opaque context structure for managing a Maxima session.
 */
struct maxima_ctx;
typedef struct maxima_ctx maxima_ctx_t;

struct maxima_expr;
typedef struct maxima_expr maxima_expr_t;

/**
 * @brief Allocate and initialize a new Maxima context.
 * @return Pointer to the allocated Maxima context.
 */
maxima_ctx_t *maxima_ctx_alloc();

/**
 * @brief Free the memory associated with a Maxima context.
 * @param ctx Pointer to the Maxima context to free.
 */
void maxima_ctx_free(maxima_ctx_t *ctx);

/**
 * @brief Add an input expression to the Maxima context.
 * @warning The input expression should end with an '$' or ';' character.
 *
 * @param ctx Pointer to the Maxima context.
 * @param expr Format string for the expression.
 * @param ... Additional arguments for the format string.
 * @return Pointer to the added maxima_expr_t structure, or NULL on error.
 */
void maxima_add_input_expr(maxima_ctx_t *ctx, const char *expr, ...);

/**
 * @brief get the built maxima command from the Maxima context.
 * @param ctx Pointer to the Maxima context.
 * @return newly allocated command string.
 */
char *maxima_get_command(maxima_ctx_t *ctx);

/**
 * @brief Get the exit code from the last Maxima run.
 * @param ctx Pointer to the Maxima context.
 * @return Exit code.
 */
int maxima_get_exitcode(maxima_ctx_t *ctx);

/**
 * @brief Get the status of the Maxima context.
 * @param ctx Pointer to the Maxima context.
 * @return Status code (MAXIMA_STATUS_OK or MAXIMA_STATUS_ERROR).
 */
maxima_status_t maxima_get_status(maxima_ctx_t *ctx);

/**
 * @brief Get the output from the last Maxima run.
 * @param ctx Pointer to the Maxima context.
 * @return Pointer to the output string.
 */
char *maxima_get_output(maxima_ctx_t *ctx);

/**
 * @brief Run the Maxima process with the current context.
 * @param ctx Pointer to the Maxima context.
 */
void maxima_run(maxima_ctx_t *ctx);

/**
 * @brief Reset the Maxima context to its initial state.
 * This clears the bash command buffer and output buffer.
 * This will also reset the maxima status. Any previous unhandled errors will be
 * cleared.
 * @param ctx Pointer to the Maxima context.
 */
void maxima_ctx_reset(maxima_ctx_t *ctx);

/* Other utilities */

/**
 * @brief Convert a c string representation of a bound to an isl compliant
 * string
 * @param bound The c string representation of the bound
 * @return A newly allocated isl string representation of the bound.
 */
char **isl_c_bound_str_to_isl_str(const char *input, int *count);

/**
 * @brief concatenate two strings  but checks not to overflow the destination
 * @param dest The destination string
 * @param src The source string to concatenate
 * @param max_size The maximum size of the destination string
 */
void trahrhe_safe_strcat(char *dest, const char *src, size_t max_size);

/**
 * @brief printf into a newly allocated string of the right size
 * @return The string, to be freed by the caller. Exits on allocation failure.
 */
char *trahrhe_asprintf(const char *format, ...)
	__attribute__((format(printf, 1, 2)));
#endif // TRAHRHE_UTIL_H