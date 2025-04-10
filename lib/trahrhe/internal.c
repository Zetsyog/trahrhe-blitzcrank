#include <assert.h>
#include <stdio.h>
#include <stdlib.h>

#include <trahrhe/internal.h>
#include <trahrhe/trahrhe.h>

#include <trahrhe/legacy/codegen.h>
#include <trahrhe/legacy/math.h>

#define TRAHRHE_MAX(a, b) ((a) > (b) ? (a) : (b))

void trahrhe_compute_tiling_set(trahrhe_context_t *context) {
	assert(context && "Context is nullptr");

	if (context->tile_level == 0) {
		return;
	}
	if (context->tiling_set_list) {
		return;
	}

	TRAHRHE_LOG_DEBUG(context, "computing tiling sets...\n");

	isl_set **set_list = malloc(sizeof(isl_set *) * context->tile_level);
	if (!set_list) {
		TRAHRHE_LOG_ERROR(context, "Failed to allocate memory for tiling sets");
		return;
	}

	for (size_t i = 0; i < context->tile_level; i++) {
		isl_set *tiling_set = nullptr;
		if (i < 1) {
			tiling_set = isl_set_copy(context->input_domain);
		} else {
			tiling_set = transform_domain_for_tiling_level(
				isl_set_copy(context->input_domain), i);
		}
		if (!tiling_set) {
			TRAHRHE_LOG_ERROR(context, "Failed to compute tiling set");
			for (size_t j = 0; j < i; j++) {
				isl_set_free(set_list[j]);
			}
			free(set_list);
			return;
		}
		set_list[i] = tiling_set;
	}

	context->tiling_set_list = set_list;
}

void trahrhe_compute_ehrhart_polynomial(trahrhe_context_t *context) {
	assert(context && "Context is nullptr");
	assert(context->input_domain && "Input domain is nullptr");

	// If polynomials are already computed, we have nothing to do
	if (context->ehrhart_polynomials != nullptr) {
		return;
	}
	TRAHRHE_LOG_DEBUG(context, "computing Ehrhart polynomials...\n");

	/* If we do not do tiling, there is only one Ehrhart polynomial for the
	whole domain. But if we do tiling, we need to compute one Ehrhart polynomial
	for each tiled dimensions, as previous tiled dimensions will become
	parameters It is kind of the same thing as for ranking polynomials Reminder:
	Ehrhart polynomial is a polynomial that counts the number of integer points
	in the dilated polytope. It is a function of the number of dimensions (and
	in case of tiling, of the lower and upper bound of previous
	dimensions).
	Therefore size of ehrhart_polynomials array is MAX(1, context->tile_level)
	*/
	size_t npolynomials = TRAHRHE_MAX(1, context->tile_level);
	isl_pw_qpolynomial **ehrhart_polynomials =
		calloc(npolynomials, sizeof(isl_pw_qpolynomial *));

	if (ehrhart_polynomials == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to allocate memory for Ehrhart "
								   "polynomials");
		return;
	}

	if (context->tile_level == 0) {
		ehrhart_polynomials[0] =
			isl_set_card(isl_set_copy(context->input_domain));
		if (ehrhart_polynomials[0] == nullptr) {
			TRAHRHE_LOG_ERROR(context, "Failed to compute Ehrhart polynomial");
			free(ehrhart_polynomials);
			return;
		}
		context->ehrhart_polynomials = ehrhart_polynomials;
		context->npolynomials = 1;
		return;
	}

	// If tiling is enabled we need to ensure tiling sets have been computed
	trahrhe_compute_tiling_set(context);
	if (context->tiling_set_list == nullptr) {
		free(ehrhart_polynomials);
		TRAHRHE_LOG_ERROR(context, "Failed to compute tiling sets");
		return;
	}

	for (size_t i = 0; i < npolynomials; i++) {
		isl_pw_qpolynomial *p =
			isl_set_card(isl_set_copy(context->tiling_set_list[i]));

		if (p == nullptr) {
			TRAHRHE_LOG_ERROR(context, "Failed to compute Ehrhart polynomials");
			for (size_t j = 0; j < i; j++) {
				isl_pw_qpolynomial_free(ehrhart_polynomials[j]);
			}
			free(ehrhart_polynomials);
			return;
		}
		ehrhart_polynomials[i] = p;
	}

	context->ehrhart_polynomials = ehrhart_polynomials;
	context->npolynomials = npolynomials;
}

void trahrhe_compute_ranking_polynomials(trahrhe_context_t *context) {
	assert(context && "Context is nullptr");
	assert(context->input_domain && "Input domain is nullptr");
	if (context->ranking_polynomials) {
		TRAHRHE_LOG_WARN(context, "Ranking polynomials already computed");
		return;
	}

	/* Ranking polynomials gives a rank for a given point
	This means that if we have a 3 dimensional space, we will have a single
	ranking polynomial. It will be a function of 3 variables and will give a
	rank for each point in the space. The rank is the number of points that
	are before the given point following the lexicographical order.
	Example: rank(i,j,k) = 2i+j+k+N

	But in the case of tiling, we will have to compute more than one ranking
	polynomial because each tiled dimension will now depend on the bounds
	of the tile coordinates. So we will have a ranking polynomial for each
	tiled dimension except the first one (it will be the same as the ranking
	without tiling).

	TL;DR: We always have to compute the ranking polynomial for the first
	dimension If we have more than one dimension tiled, we need a ranking
	polynomial for each tiled dimension after the first.context
	Therefore size of ranking_polynomials array is MAX(1, context->tile_level)
	*/
	size_t nranking = TRAHRHE_MAX(1, context->tile_level);
	isl_pw_qpolynomial **ranking_polynomials =
		malloc(sizeof(isl_pw_qpolynomial *) * nranking);
	if (!ranking_polynomials) {
		TRAHRHE_LOG_ERROR(context, "Failed to allocate memory for ranking "
								   "polynomials");
		return;
	}

	// if no tiling is done, there is only one ranking polynomial
	if (context->tile_level == 0) {
		ranking_polynomials[0] =
			isl_set_card(transform_domain_for_ranking_polynomials(
				isl_set_copy(context->input_domain)));
		if (!ranking_polynomials[0]) {
			TRAHRHE_LOG_ERROR(context, "Failed to compute ranking polynomials");
			free(ranking_polynomials);
			return;
		}
		context->ranking_polynomials = ranking_polynomials;
		context->nranking = 1;
		return;
	}

	for (size_t i = 0; i < nranking; i++) {
		isl_pw_qpolynomial *p =
			isl_set_card(transform_domain_for_ranking_polynomials(
				isl_set_copy(context->tiling_set_list[i])));

		if (p == nullptr) {
			TRAHRHE_LOG_ERROR(context, "Failed to compute ranking polynomials");
			isl_pw_qpolynomial_free(p);
			for (size_t j = 0; j < i; j++) {
				isl_pw_qpolynomial_free(ranking_polynomials[j]);
			}
			free(ranking_polynomials);
			return;
		}
		ranking_polynomials[i] = p;
	}

	context->ranking_polynomials = ranking_polynomials;
	context->nranking = nranking;
}

void trahrhe_compute_pcminmax(trahrhe_context_t *context,
							  __isl_give isl_pw_qpolynomial **pcmin,
							  __isl_give isl_pw_qpolynomial **pcmax) {
	assert(context && "Context is nullptr");
	assert(context->input_domain && "Input domain is nullptr");

	size_t nranking = 0;
	isl_pw_qpolynomial **ranking_polynomials =
		trahrhe_get_ranking_polynomials(context, &nranking);
	if (nranking == 0) {
		TRAHRHE_LOG_ERROR(context, "Failed to compute ranking polynomials");
		return;
	}

	// TODO: remove legacy code
	*pcmin = transform_ranking_polynomials_for_pc_minmax(
		isl_set_copy(context->input_domain),
		isl_pw_qpolynomial_copy(ranking_polynomials[0]), 0);
	*pcmax = transform_ranking_polynomials_for_pc_minmax(
		isl_set_copy(context->input_domain),
		isl_pw_qpolynomial_copy(ranking_polynomials[0]), 1);
	if (!*pcmin || !*pcmax) {
		TRAHRHE_LOG_WARN(context, "Failed to compute pcmin/pcmax");
	}
}

void trahrhe_compute_inverted_polynomials(trahrhe_context_t *context, int *len,
										  char ***trahrhe_expressions) {
	assert(context && "Context is nullptr");
	assert(context->input_domain && "Input domain is nullptr");
	size_t nranking = 0;
	isl_pw_qpolynomial **ranking_polynomials =
		trahrhe_get_ranking_polynomials(context, &nranking);
	if (ranking_polynomials == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to compute ranking polynomials");
		return;
	}

	isl_pw_qpolynomial *pcmin = nullptr;
	isl_pw_qpolynomial *pcmax = nullptr;
	trahrhe_compute_pcminmax(context, &pcmin, &pcmax);
	if (pcmin == nullptr || pcmax == nullptr ||
		ranking_polynomials == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to compute pcmin/pcmax");
		return;
	}

	if (context->use_dichotomy) {
		TRAHRHE_LOG_WARN(context,
						 "No computation required when using dichotomy");
		return;
	}

	*len = isl_set_dim(context->input_domain, isl_dim_set);
	char **expr_list = malloc(*len * sizeof(char *));
	if (expr_list == nullptr) {
		TRAHRHE_LOG_ERROR(context,
						  "Failed to allocate memory for trahrhe expressions");
		return;
	}
	for (int i = 0; i < *len; i++) {
		expr_list[i] = nullptr;
	}

	*trahrhe_expressions = expr_list;
}

void trahrhe_generate_c_header(trahrhe_context_t *context,
							   char *const output_file) {
	assert(context && "Context is nullptr");
	FILE *header_file = fopen(output_file, "w");
	if (!header_file) {
		TRAHRHE_LOG_ERROR(context, "Failed to open output file");
		return;
	}

	size_t npolynomials = 0;
	isl_pw_qpolynomial **ehrhart_polynomials =
		trahrhe_get_ehrhart_polynomials(context, &npolynomials);
	if (ehrhart_polynomials == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to compute Ehrhart polynomials");
		fclose(header_file);
		return;
	}
	size_t nranking = 0;
	isl_pw_qpolynomial **ranking_polynomials =
		trahrhe_get_ranking_polynomials(context, &nranking);
	if (ranking_polynomials == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to compute ranking polynomials");
		fclose(header_file);
		return;
	}

	fclose(header_file);
}
