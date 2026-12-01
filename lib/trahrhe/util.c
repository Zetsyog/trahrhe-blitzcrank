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
#include <errno.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

#include <trahrhe/internal.h>
#include <trahrhe/util.h>

#define MAXIMA_DEBUG(ctx, fmt, ...)                                            \
	do {                                                                       \
		if ((ctx)->debug) {                                                    \
			fprintf(stderr,                                                    \
					"[maxima] DEBUG: " fmt __VA_OPT__(, ) __VA_ARGS__);        \
		}                                                                      \
	} while (0)

/* Program run by maxima_run(), overridable with this environment variable */
#define MAXIMA_PROGRAM_ENV "TRAHRHE_MAXIMA"
#define MAXIMA_PROGRAM_DEFAULT "maxima"

struct maxima_ctx {
	/* maxima script: the input expressions, one after the other */
	char *input;
	/* size in byte of the input buffer */
	size_t input_size;

	/* maxima output */
	char *output;
	char *output_buffer;
	/* size in byte of the output buffer */
	size_t output_size;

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
	ctx->input = calloc(MAXIMA_CMD_BUFFER_SIZE, sizeof(char));
	if (ctx->input == nullptr) {
		fprintf(stderr, "Error: Failed to allocate memory for maxima input\n");
		free(ctx);
		exit(EXIT_FAILURE);
	}
	ctx->input_size = MAXIMA_CMD_BUFFER_SIZE;

	ctx->output = calloc(MAXIMA_OUTPUT_STRING_SIZE, sizeof(char));
	ctx->output_size = MAXIMA_OUTPUT_STRING_SIZE;
	if (ctx->output == nullptr) {
		fprintf(stderr, "Error: Failed to allocate memory for output\n");
		free(ctx->input);
		free(ctx);
		exit(EXIT_FAILURE);
	}

	ctx->output_buffer = calloc(MAXIMA_OUTPUT_BUFFER_SIZE, sizeof(char));
	if (ctx->output_buffer == nullptr) {
		fprintf(stderr, "Error: Failed to allocate memory for output buffer\n");
		free(ctx->input);
		free(ctx->output);
		free(ctx);
		exit(EXIT_FAILURE);
	}

	ctx->debug = false; // default quiet mode

	maxima_ctx_reset(ctx);
	return ctx;
}

void maxima_ctx_free(maxima_ctx_t *ctx) {
	if (ctx != nullptr) {
		free(ctx->input);
		free(ctx->output);
		free(ctx->output_buffer);
		free(ctx);
	}
}

/* Write the whole buffer, retrying on partial writes / EINTR */
static bool maxima_write_all(int fd, const char *buf, size_t len) {
	while (len > 0) {
		ssize_t n = write(fd, buf, len);
		if (n < 0) {
			if (errno == EINTR) {
				continue;
			}
			return false;
		}
		buf += n;
		len -= (size_t)n;
	}
	return true;
}

/* Append the output of maxima to ctx->output, skipping blank lines */
static bool maxima_read_output(maxima_ctx_t *ctx, FILE *out) {
	char *buffer = ctx->output_buffer;
	while (fgets(buffer, MAXIMA_OUTPUT_BUFFER_SIZE, out) != nullptr) {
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
				fprintf(stderr, "Error: Failed to allocate memory for output\n");
				return false;
			}
			ctx->output = new_output;
			ctx->output_size = new_size;
		}
		strncat(ctx->output, buffer, buffer_len);
	}
	return true;
}

/*
 * Run `maxima --very-quiet` on the script without going through a shell:
 * the expressions are never interpreted by sh, whatever they contain.
 * The script is written to an anonymous temporary file used as the
 * standard input of maxima (a pipe could deadlock on large scripts), the
 * standard output is read back through a pipe.
 */
void maxima_run(maxima_ctx_t *ctx) {
	assert(ctx != nullptr && "maxima_ctx is nullptr");

	MAXIMA_DEBUG(ctx, "running maxima wrapper\n");
	MAXIMA_DEBUG(ctx, "input: %s\n", ctx->input);

	const char *program = getenv(MAXIMA_PROGRAM_ENV);
	if (program == nullptr || *program == '\0') {
		program = MAXIMA_PROGRAM_DEFAULT;
	}

	/* script file: same bytes as the former `echo '<script>' | maxima` */
	const char *tmpdir = getenv("TMPDIR");
	char *path = trahrhe_asprintf("%s/trahrhe-maxima-XXXXXX",
								  (tmpdir && *tmpdir) ? tmpdir : "/tmp");
	int in_fd = mkstemp(path);
	if (in_fd < 0) {
		perror("trahrhe: mkstemp");
		free(path);
		ctx->status = MAXIMA_STATUS_ERROR;
		return;
	}
	unlink(path); /* removed as soon as it is closed */
	free(path);

	if (!maxima_write_all(in_fd, ctx->input, strlen(ctx->input)) ||
		!maxima_write_all(in_fd, "\n", 1) || lseek(in_fd, 0, SEEK_SET) != 0) {
		perror("trahrhe: maxima input");
		close(in_fd);
		ctx->status = MAXIMA_STATUS_ERROR;
		return;
	}

	int out_pipe[2];
	if (pipe(out_pipe) != 0) {
		perror("trahrhe: pipe");
		close(in_fd);
		ctx->status = MAXIMA_STATUS_ERROR;
		return;
	}

	fflush(stdout);
	fflush(stderr);
	pid_t pid = fork();
	if (pid < 0) {
		perror("trahrhe: fork");
		close(in_fd);
		close(out_pipe[0]);
		close(out_pipe[1]);
		ctx->status = MAXIMA_STATUS_ERROR;
		return;
	}
	if (pid == 0) {
		/* child: stdin = script, stdout = pipe, stderr unchanged */
		if (dup2(in_fd, STDIN_FILENO) < 0 ||
			dup2(out_pipe[1], STDOUT_FILENO) < 0) {
			_exit(127);
		}
		close(in_fd);
		close(out_pipe[0]);
		close(out_pipe[1]);
		execlp(program, program, "--very-quiet", (char *)nullptr);
		fprintf(stderr, "trahrhe: cannot run %s: %s\n", program,
				strerror(errno));
		_exit(127);
	}

	/* parent */
	close(in_fd);
	close(out_pipe[1]);
	FILE *out = fdopen(out_pipe[0], "r");
	bool read_ok = false;
	if (out == nullptr) {
		perror("trahrhe: fdopen");
		close(out_pipe[0]);
	} else {
		read_ok = maxima_read_output(ctx, out);
		fclose(out);
	}

	int wstatus = 0;
	while (waitpid(pid, &wstatus, 0) < 0) {
		if (errno != EINTR) {
			wstatus = 0;
			break;
		}
	}
	ctx->exitcode = WIFEXITED(wstatus) ? WEXITSTATUS(wstatus) : 128;

	if (!read_ok || ctx->exitcode != 0) {
		fprintf(stderr, "Warning: maxima command execution failed\n");
		fprintf(stderr, "Exit code: %d\n", ctx->exitcode);
		fprintf(stderr, "Command: %s --very-quiet\n", program);
		fprintf(stderr, "Input: %s\n", ctx->input);
		fprintf(stderr, "Output: %s\n", ctx->output);
		ctx->status = MAXIMA_STATUS_ERROR; // Indicate error
	}
}

void maxima_add_input_expr(maxima_ctx_t *ctx, const char *format, ...) {
	assert(ctx != nullptr && "maxima_ctx is nullptr");
	assert(format != nullptr && "expr is nullptr");

	/* Append the formatted expression to the script. Expressions should end
	 * with a '$' or ';' character. */
	va_list args;
	va_start(args, format);
	int ret = vsnprintf(nullptr, 0, format, args);
	va_end(args);
	if (ret < 0) {
		fprintf(stderr, "Error: Failed to format maxima expression\n");
		ctx->status = MAXIMA_STATUS_ERROR; // Indicate error
		return;
	}

	size_t input_len = strlen(ctx->input);
	size_t needed = input_len + (size_t)ret + 1;
	if (needed > ctx->input_size) {
		size_t new_size = ctx->input_size;
		while (new_size < needed) {
			new_size *= 2;
		}
		char *new_input = realloc(ctx->input, new_size);
		if (new_input == nullptr) {
			fprintf(stderr, "Error: Failed to allocate memory for maxima input\n");
			ctx->status = MAXIMA_STATUS_ERROR; // Indicate error
			return;
		}
		ctx->input = new_input;
		ctx->input_size = new_size;
	}

	va_start(args, format);
	vsnprintf(ctx->input + input_len, ctx->input_size - input_len, format,
			  args);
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

	memset(ctx->input, 0, ctx->input_size);
	memset(ctx->output, 0, ctx->output_size);
	memset(ctx->output_buffer, 0, MAXIMA_OUTPUT_BUFFER_SIZE);

	ctx->exitcode = 0;
	ctx->status = MAXIMA_STATUS_OK; // Reset status to OK
}

char *maxima_get_command(maxima_ctx_t *ctx) {
	assert(ctx != nullptr && "maxima_ctx is nullptr");
	assert(ctx->input != nullptr && "maxima_ctx input is nullptr");

	/* the script given to maxima on its standard input */
	return strdup(ctx->input);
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

char *trahrhe_asprintf(const char *format, ...) {
	assert(format != nullptr && "Format is nullptr");

	va_list args;
	va_start(args, format);
	int len = vsnprintf(nullptr, 0, format, args);
	va_end(args);
	if (len < 0) {
		fprintf(stderr, "Error: Failed to format string\n");
		exit(EXIT_FAILURE);
	}

	char *str = malloc((size_t)len + 1);
	if (str == nullptr) {
		fprintf(stderr, "Error: Failed to allocate memory for string\n");
		exit(EXIT_FAILURE);
	}
	va_start(args, format);
	vsnprintf(str, (size_t)len + 1, format, args);
	va_end(args);
	return str;
}
