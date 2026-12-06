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
#endif /* nullptr */
#endif /* __STDC_VERSION__ */

#include <assert.h>
#include <ctype.h>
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

#include <trahrhe/expr.h>
#include <trahrhe/internal.h>
#include <trahrhe/trahrhe.h>

#include <trahrhe/codegen/codegen.h>
#include <trahrhe/solver/solve.h>

/**
 * @brief Drop every result computed from the input domain and the options
 * @param context Pointer to the context.
 */
static void trahrhe_context_clear_cache(trahrhe_context_t *context) {
	if (context->ehrhart_polynomials != nullptr) {
		for (size_t i = 0; i < context->nehrhart; i++) {
			isl_pw_qpolynomial_free(context->ehrhart_polynomials[i]);
		}
		free(context->ehrhart_polynomials);
		context->ehrhart_polynomials = nullptr;
	}
	if (context->ranking_polynomials != nullptr) {
		for (size_t i = 0; i < context->nranking; i++) {
			isl_pw_qpolynomial_free(context->ranking_polynomials[i]);
		}
		free(context->ranking_polynomials);
		context->ranking_polynomials = nullptr;
	}
	if (context->tiling_set_list != nullptr) {
		for (size_t i = 0; i < context->ntiling_sets; i++) {
			isl_set_free(context->tiling_set_list[i]);
		}
		free(context->tiling_set_list);
		context->tiling_set_list = nullptr;
	}
	context->nehrhart = 0;
	context->nranking = 0;
	context->ntiling_sets = 0;
}

trahrhe_context_t *trahrhe_context_alloc(void) {
	trahrhe_context_t *context = malloc(sizeof(trahrhe_context_t));
	if (!context) {
		return nullptr;
	}
	context->verbosity = TRAHRHE_VERBOSITY_DEFAULT;
	context->tile_level = 0;
	context->use_dichotomy = true;
	context->isl_context = isl_ctx_alloc();
	context->input_domain = nullptr;
	context->ehrhart_polynomials = nullptr;
	context->ranking_polynomials = nullptr;
	context->tiling_set_list = nullptr;
	context->nehrhart = 0;
	context->nranking = 0;
	context->ntiling_sets = 0;
	context->gen_header_level = -1;
	return context;
}

void trahrhe_context_free(trahrhe_context_t *context) {
	if (context) {
		trahrhe_context_clear_cache(context);
		isl_set_free(context->input_domain);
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
		/* results depend on the tile level */
		if (context->tile_level != level) {
			trahrhe_context_clear_cache(context);
		}
		context->tile_level = level;
	}
}

void trahrhe_context_use_dichotomy(trahrhe_context_t *context,
								   bool use_dichotomy) {
	if (context) {
		/* ranking polynomials depend on it */
		if (context->use_dichotomy != use_dichotomy) {
			trahrhe_context_clear_cache(context);
		}
		context->use_dichotomy = use_dichotomy;
	}
}

void trahrhe_context_set_input_domain(trahrhe_context_t *context,
									  __isl_take isl_set *domain) {
	if (context == nullptr) {
		isl_set_free(domain);
		return;
	}
	trahrhe_context_clear_cache(context);
	isl_set_free(context->input_domain);
	context->input_domain = domain;
}

int trahrhe_context_parse_input_domain(trahrhe_context_t *context,
									   const char *domain_str) {
	if (context == nullptr || domain_str == nullptr) {
		return -1;
	}

	isl_set *domain = isl_set_read_from_str(context->isl_context, domain_str);
	if (domain == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to parse input domain: %s",
						  domain_str);
		return -1;
	}

	trahrhe_context_set_input_domain(context, domain);
	return 0;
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

__isl_keep isl_ctx *trahrhe_context_get_isl_ctx(trahrhe_context_t *context) {
	assert(context && "Context is null");
	return context->isl_context;
}

/**
 * @brief Common checks of the computation getters. Real checks, not asserts:
 * asserts are compiled out of the default (Release) build.
 * @param context Pointer to the context.
 * @param len Length of the getter's result, set to 0 here.
 * @return true if the results can be computed, false (after a message when
 * context is set) otherwise.
 */
static bool trahrhe_check_ready(trahrhe_context_t *context, size_t *len) {
	if (context == nullptr || len == nullptr) {
		return false;
	}
	*len = 0;
	if (context->input_domain == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Input domain is not set");
		return false;
	}
	isl_size ndim = isl_set_dim(context->input_domain, isl_dim_set);
	if (ndim <= 0) {
		TRAHRHE_LOG_ERROR(context, "Input domain has no dimensions");
		return false;
	}
	if (context->tile_level > (size_t)ndim) {
		TRAHRHE_LOG_ERROR(context,
						  "Tile level %zu is greater than the number of "
						  "dimensions of the input domain (%d)",
						  context->tile_level, (int)ndim);
		return false;
	}
	return true;
}

__isl_keep isl_pw_qpolynomial **
trahrhe_get_ehrhart_polynomials(trahrhe_context_t *context, size_t *len) {
	if (!trahrhe_check_ready(context, len)) {
		return nullptr;
	}

	if (context->ehrhart_polynomials == nullptr) {
		trahrhe_compute_ehrhart_polynomial(context);
	}
	if (context->ehrhart_polynomials == nullptr) {
		return nullptr;
	}

	*len = context->nehrhart;
	return context->ehrhart_polynomials;
}

__isl_keep isl_pw_qpolynomial **
trahrhe_get_ranking_polynomials(trahrhe_context_t *context, size_t *len) {
	if (!trahrhe_check_ready(context, len)) {
		return nullptr;
	}

	if (context->ranking_polynomials == nullptr) {
		trahrhe_compute_ranking_polynomials(context);
	}
	if (context->ranking_polynomials == nullptr) {
		return nullptr;
	}

	*len = context->nranking;
	return context->ranking_polynomials;
}

trahrhe_expr_list_t *
trahrhe_get_inverted_polynomials_expr(trahrhe_context_t *context) {
	size_t len = 0;
	if (!trahrhe_check_ready(context, &len)) {
		return nullptr;
	}
	size_t ndim = isl_set_dim(context->input_domain, isl_dim_set);

	if (context->use_dichotomy) {
		/* no closed form: every entry is NULL */
		return trahrhe_expr_list_alloc(ndim);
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

	trahrhe_expr_list_t *expr_list = trahrhe_expr_list_alloc(ndim);

	/*
		In all case we have one trahrhe expression for each dimension
		But if we do tiling, the trahrhe expressions will depend on
		the tiled set
	*/
	bool error = false;
	if (context->tile_level == 0) {
		for (size_t i = 0; i < ndim && !error; i++) {
			expr_list->exprs[i] = trahrhe_solve_ranking(
				isl_set_copy(context->input_domain), ranking_polynomials[0], i,
				context->tile_level, &error);
		}
	} else {
		for (size_t i = 0; i < context->tile_level && !error; i++) {
			expr_list->exprs[i] = trahrhe_solve_ranking(
				isl_set_copy(tiling_set[i]), ranking_polynomials[i], 0,
				context->tile_level, &error);
		}
	}

	if (error) {
		TRAHRHE_LOG_ERROR(context, "Failed to compute the exact trahrhe "
								   "expressions (try without -n / with "
								   "dichotomy)");
		trahrhe_expr_list_free(expr_list);
		return nullptr;
	}

	return expr_list;
}

int trahrhe_print_polynomial(FILE *fp, isl_pw_qpolynomial *pwqp,
							 trahrhe_polynomial_type_t type) {
	if (fp == nullptr || pwqp == nullptr ||
		(type != TRAHRHE_POLYNOMIAL_EHRHART &&
		 type != TRAHRHE_POLYNOMIAL_RANKING)) {
		return -1;
	}
	if (trahrhe_codegen_print_polynomial(
			fp, pwqp, type == TRAHRHE_POLYNOMIAL_RANKING) != 0) {
		return -1;
	}
	return ferror(fp) ? -1 : 0;
}

static bool trahrhe_is_c_identifier(const char *name) {
	if (name == nullptr || !(isalpha((unsigned char)name[0]) || name[0] == '_')) {
		return false;
	}
	for (const char *p = name + 1; *p != '\0'; p++) {
		if (!(isalnum((unsigned char)*p) || *p == '_')) {
			return false;
		}
	}
	return true;
}

int trahrhe_generate_maxcut_header(trahrhe_context_t *context, FILE *const fp,
								   const char *name) {
	size_t len = 0;
	if (fp == nullptr || !trahrhe_check_ready(context, &len)) {
		return -1;
	}
	if (!trahrhe_is_c_identifier(name)) {
		TRAHRHE_LOG_ERROR(context, "maxcut function name '%s' is not a C "
								   "identifier",
						  name != nullptr ? name : "(null)");
		return -1;
	}
	if (trahrhe_codegen_maxcut(context->input_domain, name, fp) != 0) {
		TRAHRHE_LOG_ERROR(context, "Failed to generate the maxcut header");
		return -1;
	}
	return 0;
}

int trahrhe_generate_header(trahrhe_context_t *context, FILE *const fp,
							const trahrhe_expr_list_t *trahrhe_expressions) {
	size_t len = 0;
	if (fp == nullptr || trahrhe_expressions == nullptr ||
		!trahrhe_check_ready(context, &len)) {
		return -1;
	}

	if (trahrhe_expr_list_size(trahrhe_expressions) !=
		(size_t)isl_set_dim(context->input_domain, isl_dim_set)) {
		TRAHRHE_LOG_ERROR(context,
						  "the trahrhe expressions were not computed for "
						  "this input domain");
		return -1;
	}

	if (context->gen_header_level >
		isl_set_dim(context->input_domain, isl_dim_set)) {
		TRAHRHE_LOG_ERROR(context,
						  "gen_header_level is greater than the number of "
						  "dimensions in the input domain");
		return -1;
	}

	size_t nset = 0;
	isl_set **tiling_set = trahrhe_get_tiling_set_list(context, &nset);
	if (tiling_set == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to compute tiling sets");
		return -1;
	}

	size_t npolynomials = 0;
	isl_pw_qpolynomial **ehrhart_polynomials =
		trahrhe_get_ehrhart_polynomials(context, &npolynomials);
	if (ehrhart_polynomials == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to compute Ehrhart polynomial");
		return -1;
	}

	size_t nranking = 0;
	isl_pw_qpolynomial **ranking_polynomials =
		trahrhe_get_ranking_polynomials(context, &nranking);
	if (ranking_polynomials == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to compute ranking polynomials");
		return -1;
	}

	int rc = 0;
	if (context->tile_level == 0) {
		TRAHRHE_LOG_DEBUG(context, "Generating header for tile level 0\n");
		rc = trahrhe_codegen_header(
			context->input_domain, ehrhart_polynomials[0],
			ranking_polynomials[0], trahrhe_expressions, fp);
	}

	if (context->tile_level == 1) {
		rc = trahrhe_codegen_tiling_header(
			context->input_domain, ehrhart_polynomials[0],
			ranking_polynomials[0], nullptr, nullptr, nullptr, 1,
			trahrhe_expressions, fp, context->gen_header_level);
	}

	if (context->tile_level > 1) {
		rc = trahrhe_codegen_tiling_header(
			context->input_domain, ehrhart_polynomials[0],
			ranking_polynomials[0], tiling_set + 1, ehrhart_polynomials + 1,
			ranking_polynomials + 1, context->tile_level, trahrhe_expressions,
			fp, context->gen_header_level);
	}
	if (rc != 0) {
		TRAHRHE_LOG_ERROR(context, "Failed to generate the header");
		return -1;
	}
	return ferror(fp) ? -1 : 0;
}

int trahrhe_print_expr_list(trahrhe_context_t *context, FILE *fp,
							const trahrhe_expr_list_t *list) {
	if (context == nullptr || fp == nullptr || list == nullptr) {
		return -1;
	}
	if (context->input_domain == nullptr) {
		TRAHRHE_LOG_ERROR(context, "no input domain");
		return -1;
	}
	isl_size ndim = isl_set_dim(context->input_domain, isl_dim_set);
	if (ndim < 0 || trahrhe_expr_list_size(list) != (size_t)ndim) {
		TRAHRHE_LOG_ERROR(context,
						  "the trahrhe expressions were not computed for "
						  "this input domain");
		return -1;
	}

	trahrhe_codegen_print_expressions(fp, list, context->input_domain,
									  (int)ndim);
	return ferror(fp) ? -1 : 0;
}

void trahrhe_context_set_gen_header_level(trahrhe_context_t *context,
										  int gen_header_level) {
	if (context) {
		context->gen_header_level = gen_header_level;
	}
}

int trahrhe_context_get_gen_header_level(trahrhe_context_t *context) {
	assert(context && "Context is null");
	return context->gen_header_level;
}
