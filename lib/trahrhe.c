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
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>

#include <isl/ctx.h>
#include <isl/map_type.h>
#include <isl/polynomial.h>
#include <isl/polynomial_type.h>
#include <isl/set.h>
#include <isl/space_type.h>

#include <trahrhe/internal.h>
#include <trahrhe/trahrhe.h>

#include <trahrhe/legacy/codegen.h>
#include <trahrhe/legacy/math.h>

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
	context->ranking_polynomials = nullptr;
	context->tiling_set_list = nullptr;
	context->pcmin = nullptr;
	context->pcmax = nullptr;
	context->npolynomials = 0;
	return context;
}

void trahrhe_context_free(trahrhe_context_t *context) {
	if (context) {
		if (context->input_domain != nullptr) {
			isl_set_free(context->input_domain);
		}
		if (context->ehrhart_polynomials != nullptr) {
			for (size_t i = 0; i < context->npolynomials; i++) {
				isl_pw_qpolynomial_free(context->ehrhart_polynomials[i]);
			}
			free(context->ehrhart_polynomials);
		}
		if (context->ranking_polynomials != nullptr) {
			for (size_t i = 0; i < context->npolynomials; i++) {
				isl_pw_qpolynomial_free(context->ranking_polynomials[i]);
			}
			free(context->ranking_polynomials);
		}
		if (context->tiling_set_list != nullptr) {
			for (size_t i = 0; i < context->npolynomials; i++) {
				isl_set_free(context->tiling_set_list[i]);
			}
			free(context->tiling_set_list);
		}
		if (context->pcmin != nullptr) {
			for (size_t i = 0; i < context->npolynomials; i++) {
				isl_pw_qpolynomial_free(context->pcmin[i]);
			}
			free(context->pcmin);
		}
		if (context->pcmax != nullptr) {
			for (size_t i = 0; i < context->npolynomials; i++) {
				isl_pw_qpolynomial_free(context->pcmax[i]);
			}
			free(context->pcmax);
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

void trahrhe_context_use_dichotomy(trahrhe_context_t *context,
								   bool use_dichotomy) {
	if (context) {
		context->use_dichotomy = use_dichotomy;
	}
}

void trahrhe_context_set_input_domain(trahrhe_context_t *context,
									  __isl_take isl_set *domain) {
	assert(context && "Context is null");
	assert(domain && "Domain is null");
	if (context->input_domain != nullptr) {
		isl_set_free(context->input_domain);
	}
	if (context->ehrhart_polynomials != nullptr) {
		for (size_t i = 0; i < context->npolynomials; i++) {
			isl_pw_qpolynomial_free(context->ehrhart_polynomials[i]);
		}
		free(context->ehrhart_polynomials);
		context->ehrhart_polynomials = nullptr;
		context->npolynomials = 0;
	}
	if (context->ranking_polynomials != nullptr) {
		for (size_t i = 0; i < context->npolynomials; i++) {
			isl_pw_qpolynomial_free(context->ranking_polynomials[i]);
		}
		free(context->ranking_polynomials);
		context->ranking_polynomials = nullptr;
		context->npolynomials = 0;
	}
	if (context->tiling_set_list != nullptr) {
		for (size_t i = 0; i < context->npolynomials; i++) {
			isl_set_free(context->tiling_set_list[i]);
		}
		free(context->tiling_set_list);
		context->tiling_set_list = nullptr;
		context->npolynomials = 0;
	}
	if (context->pcmin != nullptr) {
		for (size_t i = 0; i < context->npolynomials; i++) {
			isl_pw_qpolynomial_free(context->pcmin[i]);
		}
		free(context->pcmin);
		context->pcmin = nullptr;
	}
	if (context->pcmax != nullptr) {
		for (size_t i = 0; i < context->npolynomials; i++) {
			isl_pw_qpolynomial_free(context->pcmax[i]);
		}
		free(context->pcmax);
		context->pcmax = nullptr;
	}
	context->input_domain = isl_set_copy(domain);
	isl_set_free(domain);
}

void trahrhe_context_parse_input_domain(trahrhe_context_t *context,
										char *const domain_str) {
	assert(context && "Context is null");
	assert(domain_str && "Domain string is null");

	isl_set *domain = isl_set_read_from_str(context->isl_context, domain_str);
	if (domain == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to parse input domain: %s\n",
						  domain_str);
		return;
	}

	trahrhe_context_set_input_domain(context, domain);
}

__isl_give isl_set *
trahrhe_context_get_input_domain(trahrhe_context_t *context) {
	assert(context && "Context is null");
	if (!context->input_domain) {
		TRAHRHE_LOG_WARN(context, "Input domain is not set");
		return nullptr;
	}
	return isl_set_copy(context->input_domain);
}

int trahrhe_context_get_verbosity(trahrhe_context_t *context) {
	assert(context && "Context is null");
	return context->verbosity;
}

size_t trahrhe_context_get_tile_level(trahrhe_context_t *context) {
	assert(context && "Context is null");
	return context->tile_level;
}

bool trahrhe_context_get_use_dichotomy(trahrhe_context_t *context) {
	assert(context && "Context is null");
	return context->use_dichotomy;
}

__isl_give isl_ctx *trahrhe_context_get_isl_ctx(trahrhe_context_t *context) {
	assert(context && "Context is null");
	return context->isl_context;
}

__isl_give isl_pw_qpolynomial **
trahrhe_get_ehrhart_polynomials(trahrhe_context_t *context, size_t *len) {
	assert(context && "Context is null");
	assert(context->input_domain && "Input domain is null");
	assert(len && "Length pointer is null");

	if (context->ehrhart_polynomials == nullptr) {
		trahrhe_compute_ehrhart_polynomial(context);
	}

	*len = context->npolynomials;
	return context->ehrhart_polynomials;
}

__isl_give isl_pw_qpolynomial **
trahrhe_get_ranking_polynomials(trahrhe_context_t *context, size_t *len) {
	assert(context && "Context is null");
	assert(context->input_domain && "Input domain is null");
	assert(len && "Length pointer is null");

	if (context->ranking_polynomials == nullptr) {
		trahrhe_compute_ranking_polynomials(context);
	}

	*len = context->npolynomials;
	return context->ranking_polynomials;
}

char **trahrhe_get_inverted_polynomials_expr(trahrhe_context_t *context,
											 size_t *len) {
	assert(context != nullptr && "Context is null");
	assert(context->input_domain != nullptr && "Input domain is null");
	assert(len != nullptr && "Length pointer is null");

	assert(context && "Context is nullptr");
	assert(context->input_domain && "Input domain is nullptr");

	isl_size _isl_ndim = isl_set_dim(context->input_domain, isl_dim_set);
	if (_isl_ndim <= 0) {
		TRAHRHE_LOG_ERROR(context, "Input domain has no dimensions");
		return nullptr;
	}
	size_t ndim = _isl_ndim;

	if (context->use_dichotomy) {
		char **expr_list = calloc(ndim, sizeof(char *));
		if (expr_list == nullptr) {
			TRAHRHE_LOG_ERROR(
				context, "Failed to allocate memory for trahrhe expressions");
			return nullptr;
		}

		*len = ndim;
		return expr_list;
	}

	size_t nset = 0;
	isl_set **tiling_set = trahrhe_get_tiling_set_list(context, &nset);
	if (tiling_set == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to compute tiling sets");
		return nullptr;
	}

	size_t nranking = 0;
	isl_pw_qpolynomial **ranking_polynomials =
		trahrhe_get_ranking_polynomials(context, &nranking);
	if (ranking_polynomials == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to compute ranking polynomials");
		return nullptr;
	}

	size_t npcmin = 0;
	size_t npcmax = 0;
	isl_pw_qpolynomial **pcmin =
		trahrhe_get_pcmin_polynomials(context, &npcmin);
	if (pcmin == nullptr) {
		TRAHRHE_LOG_ERROR(context, "failed to compute pcmin");
		return nullptr;
	}
	isl_pw_qpolynomial **pcmax =
		trahrhe_get_pcmax_polynomials(context, &npcmax);
	if (pcmax == nullptr) {
		TRAHRHE_LOG_ERROR(context, "failed to compute pcmax");
		return nullptr;
	}

	assert(context->tile_level <= ndim &&
		   "Tiling level is greater than the number of dimensions");

	char **expr_list = calloc(ndim, sizeof(char *));
	if (expr_list == nullptr) {
		TRAHRHE_LOG_ERROR(context,
						  "Failed to allocate memory for trahrhe expressions");
		return nullptr;
	}

	/*
		In all case we have one trahrhe expression for each dimension
		But if we do tiling, the trahrhe expressions will depend on
		the tiled set
	*/
	if (context->tile_level == 0) {
		assert(ndim > 0 && "There is no dimension in the input domain");
		assert(nranking == 1 && "There is no ranking polynomial");
		assert(npcmin == nranking && npcmax == nranking &&
			   "There is no pcmin/pcmax polynomial");
		for (size_t i = 0; i < ndim; i++) {
			expr_list[i] =
				transform_ranking_polynomials_into_trahrhe_expressions(
					isl_set_copy(context->input_domain), ranking_polynomials[0],
					pcmin[0], pcmax[0], i);
		}
		*len = ndim;
	} else {
		for (size_t i = 0; i < context->tile_level; i++) {
			expr_list[i] =
				transform_ranking_polynomials_into_trahrhe_expressions(
					isl_set_copy(tiling_set[i]), ranking_polynomials[i],
					pcmin[i], pcmax[i], 0);
		}
	}

	*len = ndim;
	return expr_list;
}

void trahrhe_legacy_print_pw_qpolynomial(FILE *fd, isl_pw_qpolynomial *pwqp,
										 int polynomial_type) {
	if (!fd || !pwqp) {
		return;
	}
	print_pw_qpolynomial(fd, pwqp, polynomial_type);
}

void trahrhe_generate_header(trahrhe_context_t *context, FILE *const fp,
							 [[maybe_unused]] size_t ntrahrhe_expressions,
							 char **trahrhe_expresions) {
	assert(context && "Context is null");
	assert(fp && "Output path is null");

	size_t nset = 0;
	isl_set **tiling_set = trahrhe_get_tiling_set_list(context, &nset);
	if (tiling_set == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to compute tiling sets\n");
		return;
	}

	size_t npolynomials = 0;
	isl_pw_qpolynomial **ehrhart_polynomials =
		trahrhe_get_ehrhart_polynomials(context, &npolynomials);
	if (ehrhart_polynomials == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to compute Ehrhart polynomial\n");
		return;
	}

	size_t nranking = 0;
	isl_pw_qpolynomial **ranking_polynomials =
		trahrhe_get_ranking_polynomials(context, &nranking);
	if (ranking_polynomials == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to compute ranking polynomials\n");
		return;
	}

	size_t npcmin = 0;
	isl_pw_qpolynomial **pcmin =
		trahrhe_get_pcmin_polynomials(context, &npcmin);
	if (pcmin == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to compute pcmin\n");
		return;
	}

	size_t npcmax = 0;
	isl_pw_qpolynomial **pcmax =
		trahrhe_get_pcmax_polynomials(context, &npcmax);
	if (pcmax == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to compute pcmax\n");
		return;
	}

	if (context->tile_level == 0) {
		TRAHRHE_LOG_DEBUG(context, "Generating header for tile level 0\n");
		generate_header(context->input_domain, ehrhart_polynomials[0],
						ranking_polynomials[0], pcmin[0], pcmax[0],
						trahrhe_expresions, fp);
	}

	if (context->tile_level == 1) {
		generate_tiling_header(context->input_domain, ehrhart_polynomials[0],
							   ranking_polynomials[0], pcmin[0], pcmax[0],
							   nullptr, nullptr, nullptr, nullptr, nullptr, 1,
							   trahrhe_expresions, fp);
	}

	if (context->tile_level > 1) {
		generate_tiling_header(context->input_domain, ehrhart_polynomials[0],
							   ranking_polynomials[0], pcmin[0], pcmax[0],
							   tiling_set + 1, ehrhart_polynomials + 1,
							   ranking_polynomials + 1, pcmin + 1, pcmax + 1,
							   context->tile_level, trahrhe_expresions, fp);
	}
}

void trahrhe_legacy_print_inverted_expr(FILE *fd, char **trahrhe_expressions,
										size_t nexpr, __isl_keep isl_set *set) {
	if (fd == nullptr || trahrhe_expressions == nullptr || set == nullptr) {
		return;
	}

	print_trahrhe_expressions(fd, trahrhe_expressions, set, nexpr);
}
