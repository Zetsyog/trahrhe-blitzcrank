#ifndef __STDC_WANT_LIB_EXT1__
#define __STDC_WANT_LIB_EXT1__ 1
#else
#undef __STDC_WANT_LIB_EXT1__
#define __STDC_WANT_LIB_EXT1__ 1
#endif

#include <assert.h>
#include <stdarg.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>

#include <isl/ctx.h>
#include <isl/map_type.h>
#include <isl/polynomial.h>
#include <isl/polynomial_type.h>
#include <isl/set.h>

#include <trahrhe/legacy/codegen.h>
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
	context->input_domain = nullptr;
	context->ehrhart_polynomials = nullptr;
	context->npolynomials = 0;
	context->ranking_polynomials = nullptr;
	context->nranking = 0;
	context->tiling_set_list = nullptr;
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
			context->ehrhart_polynomials = nullptr;
			context->npolynomials = 0;
		}
		if (context->ranking_polynomials) {
			for (size_t i = 0; i < context->nranking; i++) {
				isl_pw_qpolynomial_free(context->ranking_polynomials[i]);
			}
			free(context->ranking_polynomials);
			context->ranking_polynomials = nullptr;
			context->nranking = 0;
		}
		context->input_domain = isl_set_copy(domain);
		isl_set_free(domain);
	}
}

void trahrhe_context_parse_input_domain(trahrhe_context_t *context,
										char *const domain_str) {
	assert(context && "Context is nullptr");
	assert(domain_str && "Domain string is nullptr");

	isl_set *domain = isl_set_read_from_str(context->isl_context, domain_str);
	if (!domain) {
		TRAHRHE_LOG_ERROR(context, "Failed to parse input domain: %s\n",
						  domain_str);
		return;
	}

	trahrhe_context_set_input_domain(context, domain);
}

__isl_give isl_set *
trahrhe_context_get_input_domain(trahrhe_context_t *context) {
	assert(context && "Context is nullptr");
	if (!context->input_domain) {
		TRAHRHE_LOG_WARN(context, "Input domain is not set");
		return nullptr;
	}
	return isl_set_copy(context->input_domain);
}

int trahrhe_context_get_verbosity(trahrhe_context_t *context) {
	assert(context && "Context is nullptr");
	return context->verbosity;
}

size_t trahrhe_context_get_tile_level(trahrhe_context_t *context) {
	assert(context && "Context is nullptr");
	return context->tile_level;
}

bool trahrhe_context_get_use_dichotomy(trahrhe_context_t *context) {
	assert(context && "Context is nullptr");
	return context->use_dichotomy;
}

__isl_give isl_ctx *trahrhe_context_get_isl_ctx(trahrhe_context_t *context) {
	assert(context && "Context is nullptr");
	return context->isl_context;
}

__isl_give isl_pw_qpolynomial **
trahrhe_get_ehrhart_polynomials(trahrhe_context_t *context, size_t *len) {
	assert(context && "Context is nullptr");
	assert(context->input_domain && "Input domain is nullptr");
	assert(len && "Length pointer is nullptr");

	if (context->ehrhart_polynomials == nullptr) {
		trahrhe_compute_ehrhart_polynomial(context);
	}

	*len = context->npolynomials;
	return context->ehrhart_polynomials;
}

__isl_give isl_pw_qpolynomial **
trahrhe_get_ranking_polynomials(trahrhe_context_t *context, size_t *len) {
	assert(context && "Context is nullptr");
	assert(context->input_domain && "Input domain is nullptr");
	assert(len && "Length pointer is nullptr");

	if (context->ranking_polynomials == nullptr) {
		trahrhe_compute_ranking_polynomials(context);
	}

	*len = context->nranking;
	return context->ranking_polynomials;
}

char **trahrhe_get_inverted_polynomials_expr(trahrhe_context_t *context,
											 size_t *len) {
	assert(context && "Context is nullptr");
	assert(context->input_domain && "Input domain is nullptr");
	assert(len && "Length pointer is nullptr");

	TRAHRHE_LOG_ERROR(context, "Not implemented yet");
	*len = 0;
	return nullptr;
}

void trahrhe_legacy_print_pw_qpolynomial(FILE *fd, isl_pw_qpolynomial *pwqp,
										 int polynomial_type) {
	if (!fd || !pwqp) {
		return;
	}
	print_pw_qpolynomial(fd, pwqp, polynomial_type);
}
