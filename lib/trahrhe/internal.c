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
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <barvinok/isl.h>
#include <isl/ctx.h>
#include <isl/map_type.h>
#include <isl/polynomial.h>
#include <isl/polynomial_type.h>
#include <isl/set.h>

#include <trahrhe/internal.h>
#include <trahrhe/trahrhe.h>

#include <trahrhe/legacy/math.h>

#define TRAHRHE_MAX(a, b) ((a) > (b) ? (a) : (b))

void trahrhe_compute_tiling_set(trahrhe_context_t *context) {
	assert(context && "Context is nullptr");
	if (context->tiling_set_list != nullptr) {
		return;
	}

	TRAHRHE_LOG_DEBUG(context, "computing tiling sets...\n");

	size_t nset = TRAHRHE_MAX(1, context->tile_level);
	isl_set **set_list = calloc(nset, sizeof(isl_set *));
	if (set_list == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to allocate memory for tiling sets");
		return;
	}

	for (size_t i = 0; i < nset; i++) {
		isl_set *tiling_set = nullptr;
		if (i >= 1) {
			tiling_set = transform_domain_for_tiling_level(
				isl_set_copy(context->input_domain), i);
		} else {
			tiling_set = isl_set_copy(context->input_domain);
		}

		if (tiling_set == nullptr) {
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
	context->npolynomials = nset;
}

__isl_keep isl_set **trahrhe_get_tiling_set_list(trahrhe_context_t *context,
												 size_t *len) {
	assert(context && "Context is nullptr");
	assert(context->input_domain && "Input domain is nullptr");
	assert(len && "Length pointer is null");

	if (context->tiling_set_list == nullptr) {
		trahrhe_compute_tiling_set(context);
	}

	*len = context->npolynomials;
	return context->tiling_set_list;
}

void trahrhe_compute_ehrhart_polynomial(trahrhe_context_t *context) {
	assert(context && "Context is nullptr");
	assert(context->input_domain && "Input domain is nullptr");

	// If polynomials are already computed, we have nothing to do
	if (context->ehrhart_polynomials != nullptr) {
		return;
	}
	TRAHRHE_LOG_DEBUG(context, "computing Ehrhart polynomials...\n");

	// If tiling is enabled we need to ensure tiling sets have been computed
	isl_set **tiling_set_list = nullptr;
	size_t nset = 0;
	tiling_set_list = trahrhe_get_tiling_set_list(context, &nset);
	if (tiling_set_list == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to compute tiling sets");
		return;
	}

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
	isl_pw_qpolynomial **ehrhart_polynomials =
		calloc(nset, sizeof(isl_pw_qpolynomial *));
	if (ehrhart_polynomials == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to allocate memory for Ehrhart "
								   "polynomials");
		return;
	}

	for (size_t i = 0; i < nset; i++) {
		ehrhart_polynomials[i] = isl_set_card(isl_set_copy(tiling_set_list[i]));
	}

	/* Check if the computation was successful */
	// TODO: better error handling
	for (size_t i = 0; i < nset; i++) {
		if (ehrhart_polynomials[i] == nullptr) {
			TRAHRHE_LOG_ERROR(context, "Failed to compute Ehrhart polynomials");
			for (size_t j = 0; j < nset; j++) {
				if (ehrhart_polynomials[j] != nullptr) {
					isl_pw_qpolynomial_free(ehrhart_polynomials[j]);
				}
			}
			free(ehrhart_polynomials);
			return;
		}
	}

	context->ehrhart_polynomials = ehrhart_polynomials;
	context->npolynomials = nset;
}

void trahrhe_compute_ranking_polynomials(trahrhe_context_t *context) {
	assert(context && "Context is nullptr");
	assert(context->input_domain && "Input domain is nullptr");
	if (context->ranking_polynomials) {
		TRAHRHE_LOG_WARN(context, "Ranking polynomials already computed");
		return;
	}

	isl_set **tiling_set_list = nullptr;
	size_t nset = 0;
	tiling_set_list = trahrhe_get_tiling_set_list(context, &nset);
	if (tiling_set_list == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to compute tiling sets");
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
	size_t nranking = nset;
	isl_pw_qpolynomial **ranking_polynomials =
		calloc(nranking, sizeof(isl_pw_qpolynomial *));
	if (ranking_polynomials == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to allocate memory for ranking "
								   "polynomials");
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

		if (context->use_dichotomy == false) {
			p = trahrhe_pw_qp_chamber_decomposition(context, p, i);
		}
		ranking_polynomials[i] = p;
	}

	context->ranking_polynomials = ranking_polynomials;
}

void trahrhe_compute_pcminmax_polynomials(trahrhe_context_t *context) {
	assert(context && "Context is nullptr");
	assert(context->input_domain && "Input domain is nullptr");

	/* Check if computation has not been done already l*/
	if (context->pcmin != nullptr && context->pcmax != nullptr) {
		return;
	}
	assert(context->pcmin == nullptr &&
		   "pcmin is not null (context is corrupted)");
	assert(context->pcmax == nullptr &&
		   "pcmax is not null (context is corrupted)");

	size_t nset = 0;
	isl_set **tiling_set_list = trahrhe_get_tiling_set_list(context, &nset);
	if (tiling_set_list == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to compute tiling sets");
		return;
	}
	assert(nset > 0 && "there is no tiling set");

	size_t nranking = 0;
	isl_pw_qpolynomial **ranking_polynomials =
		trahrhe_get_ranking_polynomials(context, &nranking);
	if (ranking_polynomials == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to compute ranking polynomials");
		return;
	}
	/* There should at least be one ranking polynomial (in all cases) */
	assert(nranking > 0 && "there is no ranking polynomial");

	assert(nset == nranking);

	isl_pw_qpolynomial **pcmin = nullptr;
	isl_pw_qpolynomial **pcmax = nullptr;
	pcmin = calloc(nranking, sizeof(isl_pw_qpolynomial *));
	if (pcmin == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to allocate memory for pcmin");
		return;
	}
	pcmax = calloc(nranking, sizeof(isl_pw_qpolynomial *));
	if (pcmax == nullptr) {
		TRAHRHE_LOG_ERROR(context, "Failed to allocate memory for pcmax");
		free(pcmin);
		return;
	}

	for (size_t i = 0; i < nset; i++) {
		pcmin[i] = transform_ranking_polynomials_for_pc_minmax(
			isl_set_copy(context->tiling_set_list[i]),
			isl_pw_qpolynomial_copy(ranking_polynomials[i]), TRAHRHE_MODE_MIN);

		pcmax[i] = transform_ranking_polynomials_for_pc_minmax(
			isl_set_copy(context->tiling_set_list[i]),
			isl_pw_qpolynomial_copy(ranking_polynomials[i]), TRAHRHE_MODE_MAX);
	}

	for (size_t i = 0; i < nset; i++) {
		if (pcmin[i] == nullptr || pcmax[i] == nullptr) {
			TRAHRHE_LOG_ERROR(context, "Failed to compute pcmin/pcmax");
			for (size_t j = 0; j < nset; j++) {
				if (pcmin[j] != nullptr) {
					isl_pw_qpolynomial_free(pcmin[j]);
				}
				if (pcmax[j] != nullptr) {
					isl_pw_qpolynomial_free(pcmax[j]);
				}
			}
			free(pcmin);
			free(pcmax);
			return;
		}
	}

	context->pcmin = pcmin;
	context->pcmax = pcmax;
}

__isl_keep isl_pw_qpolynomial **
trahrhe_get_pcmin_polynomials(trahrhe_context_t *context, size_t *len) {
	assert(context && "Context is nullptr");
	assert(context->input_domain && "Input domain is nullptr");
	assert(len && "Length pointer is null");

	if (context->pcmin == nullptr) {
		trahrhe_compute_pcminmax_polynomials(context);
	}
	assert(context->pcmin != nullptr && "pcmin computation failed");

	*len = context->npolynomials;
	return context->pcmin;
}

__isl_keep isl_pw_qpolynomial **
trahrhe_get_pcmax_polynomials(trahrhe_context_t *context, size_t *len) {
	assert(context && "Context is nullptr");
	assert(context->input_domain && "Input domain is nullptr");
	assert(len && "Length pointer is null");

	if (context->pcmax == nullptr) {
		trahrhe_compute_pcminmax_polynomials(context);
	}
	assert(context->pcmax != nullptr && "pcmax computation failed");

	*len = context->npolynomials;
	return context->pcmax;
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

bool trahrhe_is_str_blank(const char *str) {
	if (str == nullptr || *str == '\0') {
		return true;
	}
	while (*str != '\0') {
		if (!isspace((unsigned char)*str)) {
			return false;
		}
		str++;
	}
	return true;
}

static isl_stat trahrhe_chamber_decompose(__isl_take isl_set *chamber,
										  __isl_take isl_qpolynomial *nullcard,
										  void *user) {
	DataForChamberDecomposition *data = user;
	isl_set *set_chambered = isl_set_intersect_params(
		isl_set_copy(data->domain), __isl_take chamber);

	isl_pw_qpolynomial *piece = isl_pw_qpolynomial_alloc(
		set_chambered, isl_qpolynomial_copy(data->original_qp));

	if (data->result == nullptr) {
		data->result = piece;
	} else {
		data->result = isl_pw_qpolynomial_add(data->result, piece);
	}

	isl_qpolynomial_free(nullcard);

	return isl_stat_ok;
}

static isl_stat trahrhe_bset_decomposition(__isl_take isl_set *domain,
										   __isl_take isl_qpolynomial *piece,
										   void *user) {
	DataForRankingPolOnChambers *data = user;

	/* iterate through all basic of domain */

	isl_basic_set_list *bset_list = isl_set_get_basic_set_list(domain);
	isl_size n_bset = isl_basic_set_list_n_basic_set(bset_list);

	isl_pw_qpolynomial *result = nullptr;

	for (isl_size i = 0; i < n_bset; ++i) {
		isl_set *set = isl_set_from_basic_set(
			__isl_take isl_basic_set_list_get_at(bset_list, i));

		isl_set *trans_set = isl_set_move_dims(
			isl_set_copy(set), isl_dim_set, 0, isl_dim_param,
			data->orig_nb_param + 2 * data->tiling_level,
			isl_set_dim(set, isl_dim_param) -
				(data->orig_nb_param + 2 * data->tiling_level));

		isl_pw_qpolynomial *card_trans_set = isl_set_card(trans_set);

		DataForChamberDecomposition decompose_data = {
			.domain = set, piece, nullptr};
		isl_pw_qpolynomial_foreach_piece(
			card_trans_set, trahrhe_chamber_decompose, &decompose_data);

		if (decompose_data.result != nullptr) {
			if (result == nullptr) {
				result = isl_pw_qpolynomial_copy(decompose_data.result);
			} else {
				result = isl_pw_qpolynomial_add(
					result, isl_pw_qpolynomial_copy(decompose_data.result));
			}
			isl_pw_qpolynomial_free(decompose_data.result);
		}

		isl_pw_qpolynomial_free(card_trans_set);
		isl_set_free(set);
	}

	if (data->decomposed_qp == nullptr) {
		data->decomposed_qp = isl_pw_qpolynomial_copy(result);
	} else {
		data->decomposed_qp = isl_pw_qpolynomial_add(
			data->decomposed_qp, isl_pw_qpolynomial_copy(result));
	}

	isl_pw_qpolynomial_free(result);

	isl_basic_set_list_free(bset_list);

	isl_set_free(domain);
	isl_qpolynomial_free(piece);
	return isl_stat_ok;
}

__isl_give isl_pw_qpolynomial *
trahrhe_pw_qp_chamber_decomposition(trahrhe_context_t *context,
									__isl_take isl_pw_qpolynomial *pwqp,
									isl_size tiling_level) {
	assert(context != nullptr && "Context is nullptr");
	assert(pwqp != nullptr && "Piecewise quasi polynomial is nullptr");

	isl_pw_qpolynomial *qp = isl_pw_qpolynomial_copy(pwqp);
	isl_pw_qpolynomial_free(pwqp);

	isl_size nb_dim_param = isl_set_dim(context->input_domain, isl_dim_param);

	DataForRankingPolOnChambers data = {.decomposed_qp = nullptr,
										.orig_nb_param = nb_dim_param,
										.tiling_level = tiling_level};
	isl_pw_qpolynomial_foreach_piece(qp, trahrhe_bset_decomposition, &data);

	if (data.decomposed_qp == nullptr) {
		TRAHRHE_LOG_WARN(
			context,
			"Chamber decomposition failed. Returning original polynomial\n");
		return qp;
	}
	isl_pw_qpolynomial_free(qp);
	return data.decomposed_qp;
}
