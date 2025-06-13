#if (defined(__cplusplus) && __cplusplus >= 201103L)
#include <cstddef>
/* C2x/C23 or later? */
#elif (defined(__STDC__) && defined(__STDC_VERSION__) &&                       \
	   (__STDC_VERSION__ >= 202300L))
#include <stddef.h> /* nullptr_t */
/* pre C23, pre C++11 or non-standard */
#else
#ifndef nullptr
#define nullptr NULL
#endif // nullptr
#endif // __STDC_VERSION__

#include <assert.h>
#include <ctype.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <trahrhe/internal.h>
#include <trahrhe/util.h>

#define SAFE_SNPRINTF(buf, avail, fmt, ...)                                    \
	do {                                                                       \
		int ret_val =                                                          \
			snprintf((buf), (avail), (fmt)__VA_OPT__(, ) __VA_ARGS__);         \
		if (ret_val < 0 || ret_val >= (avail)) {                               \
			fprintf(stderr, "Error: Failed to write to buffer\n");             \
			exit(EXIT_FAILURE);                                                \
		}                                                                      \
		offset += ret_val;                                                     \
		available -= ret_val;                                                  \
	} while (0)

#define MAXIMA_DEBUG(ctx, fmt, ...)                                            \
	do {                                                                       \
		if ((ctx)->debug) {                                                    \
			fprintf(stderr,                                                    \
					"[maxima] DEBUG: " fmt __VA_OPT__(, ) __VA_ARGS__);        \
		}                                                                      \
	} while (0)

struct maxima_ctx {
	/* built bash command */
	char *bash_cmd;
	/* size in byte of the bash_cmd buffer */
	size_t bash_cmd_size;

	/* maxima output */
	char *output;
	char *output_buffer;
	/* size in byte of the output buffer */
	size_t output_size;

	int exitcode;
	int status;			// 0 for success, 1 for error
	bool debug;			// 0 for no debug, 1 for debug mode
	bool command_built; // true if the command is built
};

maxima_ctx_t *maxima_ctx_alloc() {
	maxima_ctx_t *ctx = calloc(1, sizeof(maxima_ctx_t));
	if (ctx == nullptr) {
		fprintf(stderr, "Error: Failed to allocate memory for maxima_opt_t\n");
		exit(EXIT_FAILURE);
	}
	ctx->bash_cmd = calloc(MAXIMA_CMD_BUFFER_SIZE, sizeof(char));
	if (ctx->bash_cmd == nullptr) {
		fprintf(stderr, "Error: Failed to allocate memory for bash command\n");
		free(ctx);
		exit(EXIT_FAILURE);
	}
	ctx->bash_cmd_size = MAXIMA_CMD_BUFFER_SIZE;

	ctx->output = calloc(MAXIMA_OUTPUT_STRING_SIZE, sizeof(char));
	ctx->output_size = MAXIMA_OUTPUT_STRING_SIZE;
	if (ctx->output == nullptr) {
		fprintf(stderr, "Error: Failed to allocate memory for output\n");
		free(ctx->bash_cmd);
		free(ctx);
		exit(EXIT_FAILURE);
	}

	ctx->output_buffer = calloc(MAXIMA_OUTPUT_BUFFER_SIZE, sizeof(char));
	if (ctx->output_buffer == nullptr) {
		fprintf(stderr, "Error: Failed to allocate memory for output buffer\n");
		free(ctx->bash_cmd);
		free(ctx->output);
		free(ctx);
		exit(EXIT_FAILURE);
	}

	ctx->debug = false; // default quiet mode
	ctx->command_built = false;

	maxima_ctx_reset(ctx);
	return ctx;
}

void maxima_ctx_free(maxima_ctx_t *ctx) {
	if (ctx != nullptr) {
		free(ctx->bash_cmd);
		free(ctx->output);
		free(ctx->output_buffer);
		free(ctx);
	}
}

static char *maxima_build_bash_cmd(maxima_ctx_t *ctx) {
	assert(ctx != nullptr && "maxima_ctx is nullptr");
	assert(ctx->bash_cmd != nullptr && "maxima_ctx bash command is nullptr");

	if (ctx->command_built) {
		// Command already built, no need to rebuild
		return ctx->bash_cmd;
	}

	size_t cmd_len = strlen(ctx->bash_cmd);

	int ret = snprintf(ctx->bash_cmd + cmd_len, ctx->bash_cmd_size - cmd_len,
					   "\' | maxima --very-quiet");
	if (ret < 0) {
		fprintf(stderr, "Error: Failed to build maxima bash command\n");
		return nullptr;
	}
	size_t printed_chars = ret;
	if (printed_chars >= ctx->bash_cmd_size - cmd_len) {
		fprintf(stderr, "Error: Maxima bash command buffer overflow\n");
		return nullptr;
	}
	ctx->command_built = true; // Mark command as built

	return ctx->bash_cmd;
}

void maxima_run(maxima_ctx_t *ctx) {
	assert(ctx != nullptr && "maxima_ctx is nullptr");

	MAXIMA_DEBUG(ctx, "running maxima wrapper\n");

	char *bash_cmd = maxima_build_bash_cmd(ctx);

	if (bash_cmd == nullptr) {
		fprintf(stderr, "Error: Could not build maxima bash command\n");
		ctx->status = 1; // Indicate error
		return;
	}

	MAXIMA_DEBUG(ctx, "bash command: %s\n", bash_cmd);

	FILE *pipe = popen(bash_cmd, "r");

	if (pipe == nullptr) {
		perror("popen");
		ctx->status = 1; // Indicate error
		return;
	}

	char *buffer = ctx->output_buffer;

	while ((fgets(buffer, MAXIMA_OUTPUT_BUFFER_SIZE, pipe) != nullptr)) {
		if (trahrhe_is_str_blank(buffer)) {
			continue; // Skip blank lines
		}
		size_t buffer_len = strlen(buffer);
		size_t output_len = strlen(ctx->output);
		if (ctx->output_size < output_len + buffer_len + 1) {
			size_t new_size = ((output_len + buffer_len + ctx->output_size) /
							   ctx->output_size) *
							  ctx->output_size;
			char *new_output = realloc(ctx->output, new_size);
			if (new_output == nullptr) {
				fprintf(stderr,
						"Error: Failed to allocate memory for output\n");
				ctx->status = 1; // Indicate error
				pclose(pipe);
				return;
			}
			ctx->output = new_output;
			ctx->output_size = new_size;
		}
		strncat(ctx->output, buffer, buffer_len);
	}

	ctx->exitcode = WEXITSTATUS(pclose(pipe));
	if (ctx->exitcode != 0) {
		fprintf(stderr, "Warning: maxima command execution failed\n");
		fprintf(stderr, "Exit code: %d\n", ctx->exitcode);
		fprintf(stderr, "Command: %s\n", bash_cmd);
		fprintf(stderr, "Output: %s\n", ctx->output);
		ctx->status = MAXIMA_STATUS_ERROR; // Indicate error
	}
}

void maxima_add_input_expr(maxima_ctx_t *ctx, const char *format, ...) {
	assert(ctx != nullptr && "maxima_ctx is nullptr");
	assert(format != nullptr && "expr is nullptr");

	/*
		This function will build a shell command to run maxima with the given
		input expression. The input expression in argument should end with a '$'
		or ';' character. The command will be append in the ctx->bash_cmd
		string. If the given expression is too long, the ctx->bash_cmd buffer
		will be reallocated to accommodate the new command. The ctx->bash_cmd
		must be initialized with "echo \'" (done in maxima_ctx_reset) Then
		during the maxima_run function, the command will be suffixed with "\' |
		maxima
		--very-quiet" so it can be a valid bash command.
	*/

	va_list args;
	va_start(args, expr);
	int ret = vsnprintf(nullptr, 0, format, args);
	if (ret < 0) {
		fprintf(stderr, "Error: Failed to format maxima expression\n");
		va_end(args);
		ctx->status = MAXIMA_STATUS_ERROR; // Indicate error
		return;
	}
	va_end(args);

	size_t size_needed = ret + 128; // Add some extra space for command ending

	size_t bash_cmd_len = strlen(ctx->bash_cmd);

	if (bash_cmd_len + size_needed + 1 > ctx->bash_cmd_size) {
		size_t new_size =
			((bash_cmd_len + size_needed + 1 + ctx->bash_cmd_size) /
			 ctx->bash_cmd_size) *
			ctx->bash_cmd_size;
		char *new_bash_cmd = realloc(ctx->bash_cmd, new_size);
		if (new_bash_cmd == nullptr) {
			fprintf(stderr,
					"Error: Failed to allocate memory for bash command\n");
			ctx->status = MAXIMA_STATUS_ERROR; // Indicate error
			return;
		}
		ctx->bash_cmd = new_bash_cmd;
		ctx->bash_cmd_size = new_size;
	}

	va_start(args, format);
	ret = vsnprintf(ctx->bash_cmd + bash_cmd_len,
					ctx->bash_cmd_size - bash_cmd_len, format, args);

	if (ret < 0) {
		fprintf(stderr, "Error: Failed to append to maxima bash command\n");
		va_end(args);
		ctx->status = MAXIMA_STATUS_ERROR; // Indicate error
		return;
	}
	va_end(args);
}

char *maxima_get_output(maxima_ctx_t *ctx) {
	if (ctx == nullptr || ctx->output == nullptr) {
		fprintf(stderr, "Error: Invalid maxima options or output\n");
		return nullptr;
	}

	return strdup(ctx->output);
}

int maxima_get_exitcode(maxima_ctx_t *ctx) {
	assert(ctx != nullptr && "maxima_ctx is nullptr");
	return ctx->exitcode;
}

maxima_status_t maxima_get_status(maxima_ctx_t *ctx) {
	assert(ctx != nullptr);
	return ctx->status;
}

void maxima_ctx_reset(maxima_ctx_t *ctx) {
	assert(ctx != nullptr && "maxima_ctx is nullptr");

	memset(ctx->bash_cmd, 0, ctx->bash_cmd_size);
	snprintf(ctx->bash_cmd, ctx->bash_cmd_size, "echo \'");

	memset(ctx->output, 0, ctx->output_size);

	memset(ctx->output_buffer, 0, MAXIMA_OUTPUT_BUFFER_SIZE);

	ctx->exitcode = 0;
	ctx->status = MAXIMA_STATUS_OK; // Reset status to OK
	ctx->command_built = false;
}

char *maxima_get_command(maxima_ctx_t *ctx) {
	assert(ctx != nullptr && "maxima_ctx is nullptr");
	assert(ctx->bash_cmd != nullptr && "maxima_ctx bash command is nullptr");

	return strdup(maxima_build_bash_cmd(ctx));
}

static char *str_trim(const char *start, const char *end) {
	while (start < end && isspace(*start))
		start++;
	while (end > start && isspace(*(end - 1)))
		end--;
	size_t len = end - start;
	char *res = (char *)malloc(len + 1);
	strncpy(res, start, len);
	res[len] = '\0';
	return res;
}

static void add_expr(char *expr, char ***out_list, int *count, int *capacity) {
	if (*count >= *capacity) {
		*capacity = (*capacity == 0) ? 4 : (*capacity * 2);
		*out_list = realloc(*out_list, *capacity * sizeof(char *));
	}
	(*out_list)[(*count)++] = expr;
}

static void extract_expressions(const char *expr, char ***out_list, int *count,
								int *capacity);

static void extract_ternary_recursive(const char *expr, char ***out_list,
									  int *count, int *capacity) {
	const char *qmark = nullptr;
	int depth = 0;

	// Find first '?'
	for (const char *p = expr; *p; ++p) {
		if (*p == '?') {
			qmark = p;
			break;
		} else if (*p == '(') {
			depth++;
		} else if (*p == ')') {
			depth--;
		}
	}

	if (!qmark) {
		// No more ternary: treat as leaf expression
		add_expr(str_trim(expr, expr + strlen(expr)), out_list, count,
				 capacity);
		return;
	}

	// Find matching ':'
	const char *colon = nullptr;
	depth = 0;
	for (const char *p = qmark + 1; *p; ++p) {
		if (*p == '?') {
			depth++;
		} else if (*p == ':') {
			if (depth == 0) {
				colon = p;
				break;
			} else {
				depth--;
			}
		}
	}

	if (!colon) {
		fprintf(stderr, "Malformed ternary: missing ':'\n");
		return;
	}

	// Recursively process true and false branches
	char *true_expr = str_trim(qmark + 1, colon);
	extract_expressions(true_expr, out_list, count, capacity);
	free(true_expr);

	char *false_expr = str_trim(colon + 1, expr + strlen(expr));
	extract_expressions(false_expr, out_list, count, capacity);
	free(false_expr);
}

static void extract_expressions(const char *expr, char ***out_list, int *count,
								int *capacity) {
	extract_ternary_recursive(expr, out_list, count, capacity);
}

char **isl_c_bound_str_to_isl_str(const char *input, int *out_count) {
	char **list = nullptr;
	int count = 0;
	int capacity = 0;

	if (strstr(input, "?") == nullptr) {
		// No ternary expressions, treat as single expression
		char *single_expr = str_trim(input, input + strlen(input));
		add_expr(single_expr, &list, &count, &capacity);
		*out_count = count;
		return list;
	}

	extract_expressions(input, &list, &count, &capacity);

	*out_count = count;
	return list;
}

void trahrhe_safe_strcat(char *dest, const char *src, size_t dest_size) {
	assert(dest != nullptr && "Destination string is nullptr");
	assert(src != nullptr && "Source string is nullptr");

	size_t dest_len = strlen(dest);
	size_t src_len = strlen(src);

	if (dest_len + src_len + 1 > dest_size) {
		fprintf(stderr,
				"Error: Destination buffer overflow in trahrhe_safe_strcat\n");
		exit(EXIT_FAILURE);
	}

	strncat(dest, src, dest_size - dest_len - 1);
}
