#include <assert.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>

#include <isl/map.h>

#include <barvinok/isl.h>

#include <trahrhe/legacy/math.h>
#include <trahrhe/trahrhe.h>

#include <trahrhe/internal.h>

trahrhe_context_t *trahrhe_context_alloc() {
	trahrhe_context_t *context = malloc(sizeof(trahrhe_context_t));
	if (!context) {
		fprintf(stderr, "Failed to allocate memory for context\n");
		exit(EXIT_FAILURE);
	}
	context->verbosity = TRAHRHE_VERBOSITY_DEFAULT;
	context->tile_level = 0;
	context->use_dichotomy = true;
	context->isl_context = isl_ctx_alloc();
	context->input_domain = NULL;
	context->ehrhart_polynomials = NULL;
	context->npolynomials = 0;
	context->ranking_polynomials = NULL;
	context->nranking = 0;
	context->tiling_set_list = NULL;
	return context;
}

void trahrhe_context_free(trahrhe_context_t *context) {
	if (context) {
		if (context->input_domain) {
			isl_set_free(context->input_domain);
		}
		if (context->ehrhart_polynomials) {
			for (size_t i = 0; i < context->npolynomials; i++) {
				isl_pw_qpolynomial_free(context->ehrhart_polynomials[i]);
			}
			free(context->ehrhart_polynomials);
		}
		if (context->ranking_polynomials) {
			for (size_t i = 0; i < context->nranking; i++) {
				isl_pw_qpolynomial_free(context->ranking_polynomials[i]);
			}
			free(context->ranking_polynomials);
		}
		if (context->tiling_set_list) {
			for (size_t i = 0; i < context->tile_level; i++) {
				isl_set_free(context->tiling_set_list[i]);
			}
			free(context->tiling_set_list);
		}
		isl_ctx_free(context->isl_context);
		free(context);
	}
}

void trahrhe_log(trahrhe_context_t *context, int level, const char *format,
				 ...) {
	if (context->verbosity >= level) {
		fprintf(stderr, "[trahrhe] ");
		if (level == TRAHRHE_VERBOSITY_ERROR) {
			fprintf(stderr, "ERROR: ");
		} else if (level == TRAHRHE_VERBOSITY_WARNING) {
			fprintf(stderr, "WARNING: ");
		} else if (level == TRAHRHE_VERBOSITY_INFO) {
			fprintf(stderr, "INFO: ");
		} else if (level == TRAHRHE_VERBOSITY_DEBUG) {
			fprintf(stderr, "DEBUG: ");
		}
		va_list args;
		va_start(args, format);
		vfprintf(TRAHRHE_LOG_FILE, format, args);
		va_end(args);
	}
}

void trahrhe_context_set_verbosity(trahrhe_context_t *context, int verbosity) {
	if (context) {
		context->verbosity = verbosity;
	}
}
void trahrhe_context_set_tile_level(trahrhe_context_t *context, size_t level) {
	if (context) {
		context->tile_level = level;
	}
}

void trahrhe_context_set_use_dichotomy(trahrhe_context_t *context,
									   bool use_dichotomy) {
	if (context) {
		context->use_dichotomy = use_dichotomy;
	}
}

void trahrhe_context_set_input_domain(trahrhe_context_t *context,
									  __isl_give isl_set *domain) {
	if (context) {
		if (context->input_domain) {
			isl_set_free(context->input_domain);
		}
		if (context->ehrhart_polynomials) {
			for (size_t i = 0; i < context->npolynomials; i++) {
				isl_pw_qpolynomial_free(context->ehrhart_polynomials[i]);
			}
			free(context->ehrhart_polynomials);
			context->ehrhart_polynomials = NULL;
			context->npolynomials = 0;
		}
		if (context->ranking_polynomials) {
			for (size_t i = 0; i < context->nranking; i++) {
				isl_pw_qpolynomial_free(context->ranking_polynomials[i]);
			}
			free(context->ranking_polynomials);
			context->ranking_polynomials = NULL;
			context->nranking = 0;
		}
		context->input_domain = isl_set_copy(domain);
		isl_set_free(domain);
	}
}

void trahrhe_context_parse_input_domain(trahrhe_context_t *context,
										char *const domain_str) {
	assert(context && "Context is NULL");
	assert(domain_str && "Domain string is NULL");

	isl_set *domain = isl_set_read_from_str(context->isl_context, domain_str);
	if (!domain) {
		trahrhe_log_error(context, "Failed to parse input domain: %s\n",
						  domain_str);
		return;
	}

	trahrhe_context_set_input_domain(context, domain);
}

void trahrhe_log_error(trahrhe_context_t *context, const char *format, ...) {
	va_list args;
	va_start(args, format);
	trahrhe_log(context, TRAHRHE_VERBOSITY_ERROR, format, args);
	va_end(args);
}

void trahrhe_log_warning(trahrhe_context_t *context, const char *format, ...) {
	va_list args;
	va_start(args, format);
	trahrhe_log(context, TRAHRHE_VERBOSITY_WARNING, format, args);
	va_end(args);
}

void trahrhe_log_info(trahrhe_context_t *context, const char *format, ...) {
	va_list args;
	va_start(args, format);
	trahrhe_log(context, TRAHRHE_VERBOSITY_INFO, format, args);
	va_end(args);
}

void trahrhe_log_debug(trahrhe_context_t *context, const char *format, ...) {
	va_list args;
	va_start(args, format);
	trahrhe_log(context, TRAHRHE_VERBOSITY_DEBUG, format, args);
	va_end(args);
}

__isl_give isl_set *
trahrhe_context_get_input_domain(trahrhe_context_t *context) {
	assert(context && "Context is NULL");
	if (!context->input_domain) {
		trahrhe_log_warning(context, "Input domain is not set");
		return NULL;
	}
	return isl_set_copy(context->input_domain);
}

int trahrhe_context_get_verbosity(trahrhe_context_t *context) {
	assert(context && "Context is NULL");
	return context->verbosity;
}

size_t trahrhe_context_get_tile_level(trahrhe_context_t *context) {
	assert(context && "Context is NULL");
	return context->tile_level;
}

bool trahrhe_context_get_use_dichotomy(trahrhe_context_t *context) {
	assert(context && "Context is NULL");
	return context->use_dichotomy;
}

__isl_give isl_ctx *trahrhe_context_get_isl_ctx(trahrhe_context_t *context) {
	assert(context && "Context is NULL");
	return context->isl_context;
}

__isl_give isl_pw_qpolynomial **
trahrhe_get_ehrhart_polynomials(trahrhe_context_t *context, size_t *len) {
	assert(context && "Context is NULL");
	assert(context->input_domain && "Input domain is NULL");
	assert(len && "Length pointer is NULL");

	if (context->ehrhart_polynomials == NULL) {
		trahrhe_compute_ehrhart_polynomial(context);
	}

	*len = context->npolynomials;
	return context->ehrhart_polynomials;
}

__isl_give isl_pw_qpolynomial **
trahrhe_get_ranking_polynomials(trahrhe_context_t *context, size_t *len) {
	assert(context && "Context is NULL");
	assert(context->input_domain && "Input domain is NULL");
	assert(len && "Length pointer is NULL");

	if (context->ranking_polynomials == NULL) {
		trahrhe_compute_ranking_polynomials(context);
	}

	*len = context->nranking;
	return context->ranking_polynomials;
}

char **trahrhe_get_inverted_polynomials_expr(trahrhe_context_t *context,
											 size_t *len) {
	assert(context && "Context is NULL");
	assert(context->input_domain && "Input domain is NULL");
	assert(len && "Length pointer is NULL");

	trahrhe_log_error(context, "Not implemented yet");
	*len = 0;
	return NULL;
}