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

struct maxima_expr {
	/*
		Expression to be evaluated by maxima
	*/
	char *expr;
	size_t expr_len;
};

struct maxima_ctx {
	/*
		List of maxima input expressions
		Must be ended with an escaped maxima expression terminator
	*/
	maxima_expr_t *input_exprs;
	size_t input_exprs_len;
	size_t output_allocated_size;
	char *output;
	int exitcode;
	int status; // 0 for success, 1 for error
	bool debug; // 0 for no debug, 1 for debug mode
};

maxima_ctx_t *maxima_ctx_alloc() {
	maxima_ctx_t *ctx = calloc(1, sizeof(maxima_ctx_t));
	if (ctx == nullptr) {
		fprintf(stderr, "Error: Failed to allocate memory for maxima_opt_t\n");
		exit(EXIT_FAILURE);
	}
	ctx->input_exprs_len = 10;
	ctx->input_exprs = calloc(ctx->input_exprs_len, sizeof(maxima_expr_t));
	if (ctx->input_exprs == nullptr) {
		fprintf(stderr,
				"Error: Failed to allocate memory for input expressions\n");
		free(ctx);
		exit(EXIT_FAILURE);
	}

	ctx->output = calloc(MAXIMA_OUTPUT_BUFFER_SIZE * 2, sizeof(char));
	ctx->output_allocated_size = MAXIMA_OUTPUT_BUFFER_SIZE * 2;
	ctx->debug = false; // default quiet mode
	return ctx;
}

void maxima_ctx_free(maxima_ctx_t *ctx) {
	if (ctx != nullptr) {
		for (size_t i = 0; i < ctx->input_exprs_len; ++i) {
			if (ctx->input_exprs[i].expr != nullptr) {
				free(ctx->input_exprs[i].expr);
			}
		}
		free(ctx->input_exprs);
		// output should always be allocated
		free(ctx->output);
		free(ctx);
	}
}

static char *maxima_build_bash_cmd(maxima_ctx_t *ctx) {
	if (ctx == nullptr || ctx->input_exprs == nullptr ||
		ctx->input_exprs_len == 0) {
		fprintf(stderr, "Error: Invalid maxima options\n");
		return nullptr;
	}
	size_t cmd_size = 0;
	for (size_t i = 0; i < ctx->input_exprs_len; ++i) {
		cmd_size += ctx->input_exprs[i].expr_len;
		cmd_size += 2; // for string terminator + maxima terminator
	}
	cmd_size += 128; // Additional space for command structure

	char *bash_cmd = calloc(cmd_size, sizeof(char));
	if (bash_cmd == nullptr) {
		fprintf(stderr, "Error: Failed to allocate memory for bash command\n");
		return nullptr;
	}
	int offset = 0;
	int available = cmd_size;

	SAFE_SNPRINTF(bash_cmd + offset, available, "echo \'");

	for (size_t i = 0; i < ctx->input_exprs_len; ++i) {
		if (ctx->input_exprs[i].expr == nullptr) {
			continue; // Skip null expressions
		}
		char *terminator = "";
		if (ctx->input_exprs[i].expr[ctx->input_exprs[i].expr_len - 1] != ';' &&
			ctx->input_exprs[i].expr[ctx->input_exprs[i].expr_len - 1] != '$') {
			terminator = "$";
		}
		SAFE_SNPRINTF(bash_cmd + offset, available, "%s%s",
					  ctx->input_exprs[i].expr, terminator);
	}

	SAFE_SNPRINTF(bash_cmd + offset, available, "\' | maxima --very-quiet");

	return bash_cmd;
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

	// TODO: should this be heap allocated?
	char buffer[MAXIMA_OUTPUT_BUFFER_SIZE] = {0};

	while ((fgets(buffer, MAXIMA_OUTPUT_BUFFER_SIZE, pipe) != nullptr)) {
		if (!trahrhe_is_str_blank(buffer)) {
			size_t buffer_len = strlen(buffer);
			if (ctx->output_allocated_size <
				strlen(ctx->output) + buffer_len + 1) {
				size_t new_size = ctx->output_allocated_size * 2;
				char *new_output = realloc(ctx->output, new_size);
				if (new_output == nullptr) {
					fprintf(stderr,
							"Error: Failed to allocate memory for output\n");
					ctx->status = 1; // Indicate error
					pclose(pipe);
					free(bash_cmd);

					return;
				}
				ctx->output = new_output;
				ctx->output_allocated_size = new_size;
			}
			strncat(ctx->output, buffer, buffer_len);
		}
	}

	ctx->exitcode = WEXITSTATUS(pclose(pipe));
	if (ctx->exitcode != 0) {
		fprintf(stderr, "Warning: maxima command execution failed\n");
		fprintf(stderr, "Exit code: %d\n", ctx->exitcode);
		fprintf(stderr, "Command: %s\n", bash_cmd);
		fprintf(stderr, "Output: %s\n", ctx->output);
		ctx->status = MAXIMA_STATUS_ERROR; // Indicate error
	}
	free(bash_cmd);
}

char *maxima_format_expr(const char *fmt, va_list args) {
	if (fmt == nullptr) {
		return nullptr;
	}
	va_list args_copy;
	va_copy(args_copy, args);
	int needed = vsnprintf(nullptr, 0, fmt, args_copy);
	va_end(args_copy);

	if (needed < 0) {
		return nullptr;
	}

	char *buf = malloc((size_t)needed + 1);

	if (buf == nullptr) {
		return nullptr;
	}

	vsnprintf(buf, (size_t)needed + 1, fmt, args);
	return buf;
}

maxima_expr_t *maxima_add_input_expr(maxima_ctx_t *ctx, const char *expr, ...) {
	assert(ctx != nullptr && "maxima_ctx is nullptr");
	assert(expr != nullptr && "expr is nullptr");

	if (ctx->input_exprs_len == 0) {
		fprintf(stderr, "Error: No input expressions allocated\n");
		return nullptr;
	}

	va_list args;
	va_start(args, expr);
	char *formatted_expr = maxima_format_expr(expr, args);
	va_end(args);

	if (formatted_expr == nullptr) {
		fprintf(stderr, "Error: Failed to format maxima expression\n");
		return nullptr;
	}

	// Find a free slot
	size_t idx = 0;
	for (; idx < ctx->input_exprs_len; ++idx) {
		if (ctx->input_exprs[idx].expr == nullptr) {
			break;
		}
	}
	if (idx == ctx->input_exprs_len) {
		// No free slot, expand array
		size_t new_len = ctx->input_exprs_len * 2;
		maxima_expr_t *new_exprs =
			realloc(ctx->input_exprs, new_len * sizeof(maxima_expr_t));
		if (new_exprs == nullptr) {
			fprintf(stderr, "Error: Failed to expand input expressions\n");
			free(formatted_expr);
			return nullptr;
		}
		memset(new_exprs + ctx->input_exprs_len, 0,
			   (new_len - ctx->input_exprs_len) * sizeof(maxima_expr_t));
		ctx->input_exprs = new_exprs;
		idx = ctx->input_exprs_len;
		ctx->input_exprs_len = new_len;
	}

	ctx->input_exprs[idx].expr = formatted_expr;
	ctx->input_exprs[idx].expr_len = strlen(formatted_expr);

	return &(ctx->input_exprs[idx]);
}

char *maxima_get_output(maxima_ctx_t *ctx) {
	if (ctx == nullptr || ctx->output == nullptr) {
		fprintf(stderr, "Error: Invalid maxima options or output\n");
		return nullptr;
	}

	return strdup(ctx->output);
}

int maxima_get_exitcode(maxima_ctx_t *ctx) {
	if (ctx == nullptr) {
		fprintf(stderr, "Error: Invalid maxima options\n");
		return -1;
	}

	return ctx->exitcode;
}

maxima_status_t maxima_get_status(maxima_ctx_t *ctx) {
	assert(ctx != nullptr);

	return ctx->status;
}