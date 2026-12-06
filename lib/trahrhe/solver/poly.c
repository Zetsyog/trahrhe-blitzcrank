#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <isl/aff.h>
#include <isl/polynomial.h>
#include <isl/space.h>
#include <isl/val.h>

#include <trahrhe/solver/poly.h>
#include <trahrhe/util.h>

/**
 * @brief Append to a malloc'd string (nullptr counts as "")
 * @param str The string, freed.
 * @param suffix The text to append.
 * @return The new string, malloc'd.
 */
static char *trahrhe_str_append(char *str, const char *suffix) {
	char *res = trahrhe_asprintf("%s%s", str != nullptr ? str : "", suffix);
	free(str);
	return res;
}

struct trahrhe_coeff_data {
	unsigned pos;
	isl_space *space;
	/** @brief coefficient text per exponent of the main parameter */
	char **coeffs;
	int n_coeffs;
	bool error;
};

/**
 * @brief "a*b*b" for the factors of term other than the main parameter
 * @param term The term.
 * @param data Position of the main parameter and space naming the others.
 * @return The factors, malloc'd, nullptr when there is none.
 */
static char *trahrhe_term_factors(isl_term *term,
								  const struct trahrhe_coeff_data *data) {
	char *factors = nullptr;
	static const enum isl_dim_type types[] = {isl_dim_param, isl_dim_set};
	for (size_t t = 0; t < sizeof(types) / sizeof(types[0]); t++) {
		enum isl_dim_type type = types[t];
		unsigned n = isl_term_dim(term, type);
		for (unsigned i = 0; i < n; i++) {
			if (type == isl_dim_param && i == data->pos) {
				continue;
			}
			int exp = isl_term_get_exp(term, type, i);
			const char *name = isl_space_get_dim_name(data->space, type, i);
			for (int e = 0; e < exp; e++) {
				char *factor = trahrhe_asprintf("%s(long double)%s",
												factors != nullptr ? "*" : "",
												name != nullptr ? name : "?");
				factors = trahrhe_str_append(factors, factor);
				free(factor);
			}
		}
	}
	return factors;
}

/**
 * @brief "n.0L" or "n.0L/d.0L" for the absolute value of v
 * @param v A rational value.
 * @return The C expression, malloc'd.
 */
static char *trahrhe_abs_val_to_c(__isl_keep isl_val *v) {
	isl_val *den = isl_val_get_den_val(v);
	/* isl 0.20 has no isl_val_get_num_val() */
	isl_val *num = isl_val_abs(isl_val_mul(isl_val_copy(v), isl_val_copy(den)));
	char *num_str = isl_val_to_str(num);
	char *den_str = isl_val_to_str(den);
	char *res = isl_val_is_one(den)
					? trahrhe_asprintf("%s.0L", num_str)
					: trahrhe_asprintf("%s.0L/%s.0L", num_str, den_str);
	free(num_str);
	free(den_str);
	isl_val_free(num);
	isl_val_free(den);
	return res;
}

static isl_stat trahrhe_add_term(__isl_take isl_term *term, void *user) {
	struct trahrhe_coeff_data *data = user;

	if (isl_term_dim(term, isl_dim_div) > 0) {
		/* periodic coefficient: not a polynomial */
		data->error = true;
		isl_term_free(term);
		return isl_stat_error;
	}

	int exp = isl_term_get_exp(term, isl_dim_param, data->pos);
	isl_val *coeff = isl_term_get_coefficient_val(term);
	if (exp < 0 || coeff == nullptr) {
		data->error = true;
		isl_val_free(coeff);
		isl_term_free(term);
		return isl_stat_error;
	}
	if (exp >= data->n_coeffs) {
		data->coeffs = realloc(data->coeffs, (exp + 1) * sizeof(char *));
		if (data->coeffs == nullptr) {
			fprintf(stderr, "Error: out of memory\n");
			exit(EXIT_FAILURE);
		}
		for (int e = data->n_coeffs; e <= exp; e++) {
			data->coeffs[e] = nullptr;
		}
		data->n_coeffs = exp + 1;
	}

	char *factors = trahrhe_term_factors(term, data);
	bool negative = isl_val_is_neg(coeff);
	char *text;
	isl_val *abs = isl_val_abs(isl_val_copy(coeff));
	if (factors != nullptr && isl_val_is_one(abs)) {
		text = strdup(factors);
	} else {
		char *num = trahrhe_abs_val_to_c(abs);
		text = factors != nullptr ? trahrhe_asprintf("%s*%s", num, factors)
								  : strdup(num);
		free(num);
	}
	isl_val_free(abs);

	char *sep;
	if (data->coeffs[exp] == nullptr) {
		sep = negative ? "-" : "";
	} else {
		sep = negative ? " - " : " + ";
	}
	char *signed_text = trahrhe_asprintf("%s%s", sep, text);
	data->coeffs[exp] = trahrhe_str_append(data->coeffs[exp], signed_text);

	free(signed_text);
	free(text);
	free(factors);
	isl_val_free(coeff);
	isl_term_free(term);
	return isl_stat_ok;
}

int trahrhe_univariate_from_qpolynomial(__isl_keep isl_qpolynomial *qp,
										unsigned pos,
										trahrhe_univariate_t *poly) {
	struct trahrhe_coeff_data data = {pos, isl_qpolynomial_get_domain_space(qp),
									  nullptr, 0, false};
	*poly = (trahrhe_univariate_t){0, nullptr};

	if (data.space == nullptr ||
		isl_qpolynomial_foreach_term(qp, trahrhe_add_term, &data) !=
			isl_stat_ok ||
		data.error) {
		for (int e = 0; e < data.n_coeffs; e++) {
			free(data.coeffs[e]);
		}
		free(data.coeffs);
		isl_space_free(data.space);
		return -1;
	}
	isl_space_free(data.space);

	/* isl only gives the nonzero terms */
	poly->degree = data.n_coeffs > 0 ? data.n_coeffs - 1 : 0;
	poly->coeffs = calloc(poly->degree + 1, sizeof(char *));
	if (poly->coeffs == nullptr) {
		fprintf(stderr, "Error: out of memory\n");
		exit(EXIT_FAILURE);
	}
	for (int e = 0; e <= poly->degree; e++) {
		poly->coeffs[e] = e < data.n_coeffs && data.coeffs[e] != nullptr
							  ? data.coeffs[e]
							  : strdup("0.0L");
	}
	free(data.coeffs);
	return 0;
}

void trahrhe_univariate_clear(trahrhe_univariate_t *poly) {
	if (poly == nullptr || poly->coeffs == nullptr) {
		return;
	}
	for (int e = 0; e <= poly->degree; e++) {
		free(poly->coeffs[e]);
	}
	free(poly->coeffs);
	*poly = (trahrhe_univariate_t){0, nullptr};
}

__isl_give isl_qpolynomial *
trahrhe_qpolynomial_substitute_params(__isl_take isl_qpolynomial *qp,
									  unsigned first, unsigned n,
									  __isl_keep isl_aff **subs) {
	if (qp == nullptr || n == 0) {
		return qp;
	}
	isl_space *space = isl_qpolynomial_get_domain_space(qp);
	isl_qpolynomial **qps = calloc(n, sizeof(*qps));
	if (qps == nullptr) {
		fprintf(stderr, "Error: out of memory\n");
		exit(EXIT_FAILURE);
	}
	bool ok = true;
	for (unsigned i = 0; i < n && ok; i++) {
		isl_aff *aff =
			isl_aff_align_params(isl_aff_copy(subs[i]), isl_space_copy(space));
		qps[i] = isl_qpolynomial_from_aff(aff);
		ok = qps[i] != nullptr;
	}
	if (ok) {
		qp = isl_qpolynomial_substitute(qp, isl_dim_param, first, n, qps);
	} else {
		qp = isl_qpolynomial_free(qp);
	}
	for (unsigned i = 0; i < n; i++) {
		isl_qpolynomial_free(qps[i]);
	}
	free(qps);
	isl_space_free(space);
	return qp;
}

static isl_stat trahrhe_term_has_div(__isl_take isl_term *term, void *user) {
	bool *has_div = user;
	if (isl_term_dim(term, isl_dim_div) > 0) {
		*has_div = true;
	}
	isl_term_free(term);
	return isl_stat_ok;
}

int trahrhe_qpolynomial_has_divs(__isl_keep isl_qpolynomial *qp) {
	bool has_div = false;
	if (isl_qpolynomial_foreach_term(qp, trahrhe_term_has_div, &has_div) !=
		isl_stat_ok) {
		return -1;
	}
	return has_div;
}
