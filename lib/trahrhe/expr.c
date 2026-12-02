#include <stdbool.h>
#include <stdlib.h>
#include <string.h>

#include <barvinok/isl.h>
#include <isl/ctx.h>
#include <isl/polynomial.h>
#include <isl/printer.h>
#include <isl/set.h>

#include <trahrhe/expr.h>
#include <trahrhe/internal.h>
#include <trahrhe/trahrhe.h>

static void *trahrhe_expr_xrealloc(void *ptr, size_t size) {
	void *res = realloc(ptr, size);
	if (res == nullptr) {
		fprintf(stderr, "[trahrhe] ERROR: out of memory\n");
		exit(EXIT_FAILURE);
	}
	return res;
}

trahrhe_expr_t *trahrhe_expr_alloc(void) {
	trahrhe_expr_t *expr = trahrhe_expr_xrealloc(nullptr, sizeof(*expr));
	*expr = (trahrhe_expr_t){0};
	return expr;
}

static void trahrhe_expr_piece_clear(trahrhe_expr_piece_t *piece) {
	isl_pw_qpolynomial_free(piece->rank_min);
	isl_pw_qpolynomial_free(piece->rank_max);
	isl_set_free(piece->domain);
	isl_set_free(piece->check);
	free(piece->value);
	if (piece->coeffs != nullptr) {
		for (int k = 0; k <= piece->degree; k++) {
			free(piece->coeffs[k]);
		}
		free(piece->coeffs);
	}
}

void trahrhe_expr_free(trahrhe_expr_t *expr) {
	if (expr == nullptr) {
		return;
	}
	for (size_t i = 0; i < expr->n; i++) {
		trahrhe_expr_piece_clear(&expr->pieces[i]);
	}
	free(expr->pieces);
	free(expr);
}

static char *trahrhe_expr_strdup(const char *str) {
	char *dup = trahrhe_expr_xrealloc(nullptr, strlen(str) + 1);
	memcpy(dup, str, strlen(str) + 1);
	return dup;
}

static void trahrhe_expr_append(trahrhe_expr_t *expr,
								trahrhe_expr_piece_t piece) {
	if (expr->n == expr->cap) {
		expr->cap = expr->cap == 0 ? 4 : 2 * expr->cap;
		expr->pieces = trahrhe_expr_xrealloc(expr->pieces,
											 expr->cap * sizeof(*expr->pieces));
	}
	expr->pieces[expr->n++] = piece;
}

int trahrhe_expr_add_piece(trahrhe_expr_t *expr,
						   __isl_take isl_pw_qpolynomial *rank_min,
						   __isl_take isl_pw_qpolynomial *rank_max,
						   __isl_take isl_set *domain,
						   __isl_take isl_set *check, const char *value) {
	trahrhe_expr_piece_t piece = {.rank_min = rank_min,
								  .rank_max = rank_max,
								  .domain = domain,
								  .check = check};
	if (expr == nullptr || rank_min == nullptr || rank_max == nullptr ||
		domain == nullptr || check == nullptr || value == nullptr) {
		trahrhe_expr_piece_clear(&piece);
		return -1;
	}
	piece.value = trahrhe_expr_strdup(value);
	trahrhe_expr_append(expr, piece);
	return 0;
}

int trahrhe_expr_add_polynomial_piece(trahrhe_expr_t *expr,
									  __isl_take isl_pw_qpolynomial *rank_min,
									  __isl_take isl_pw_qpolynomial *rank_max,
									  __isl_take isl_set *domain,
									  __isl_take isl_set *check, int degree,
									  char *const *coeffs) {
	trahrhe_expr_piece_t piece = {.rank_min = rank_min,
								  .rank_max = rank_max,
								  .domain = domain,
								  .check = check};
	bool ok = expr != nullptr && rank_min != nullptr && rank_max != nullptr &&
			  domain != nullptr && check != nullptr && degree >= 1 &&
			  coeffs != nullptr;
	for (int k = 0; ok && k <= degree; k++) {
		ok = coeffs[k] != nullptr;
	}
	if (!ok) {
		trahrhe_expr_piece_clear(&piece);
		return -1;
	}
	piece.degree = degree;
	piece.coeffs =
		trahrhe_expr_xrealloc(nullptr, (degree + 1) * sizeof(*piece.coeffs));
	for (int k = 0; k <= degree; k++) {
		piece.coeffs[k] = trahrhe_expr_strdup(coeffs[k]);
	}
	trahrhe_expr_append(expr, piece);
	return 0;
}

trahrhe_expr_list_t *trahrhe_expr_list_alloc(size_t n) {
	trahrhe_expr_list_t *list = trahrhe_expr_xrealloc(nullptr, sizeof(*list));
	list->n = n;
	list->exprs = calloc(n > 0 ? n : 1, sizeof(*list->exprs));
	if (list->exprs == nullptr) {
		fprintf(stderr, "[trahrhe] ERROR: out of memory\n");
		exit(EXIT_FAILURE);
	}
	return list;
}

bool trahrhe_expr_list_has_expr(const trahrhe_expr_list_t *list) {
	for (size_t i = 0; list != nullptr && i < list->n; i++) {
		if (list->exprs[i] != nullptr) {
			return true;
		}
	}
	return false;
}

void trahrhe_expr_list_free(trahrhe_expr_list_t *list) {
	if (list == nullptr) {
		return;
	}
	for (size_t i = 0; i < list->n; i++) {
		trahrhe_expr_free(list->exprs[i]);
	}
	free(list->exprs);
	free(list);
}

/* print pwqp in C format */
static char *trahrhe_pw_qpolynomial_to_c_str(isl_pw_qpolynomial *pwqp) {
	isl_printer *p = isl_printer_to_str(isl_pw_qpolynomial_get_ctx(pwqp));
	p = isl_printer_set_output_format(p, ISL_FORMAT_C);
	p = isl_printer_print_pw_qpolynomial(p, pwqp);
	char *str = isl_printer_get_str(p);
	isl_printer_free(p);
	return str;
}

static char *trahrhe_strdup_or_null(const char *str) {
	if (str == nullptr) {
		return nullptr;
	}
	char *dup = trahrhe_expr_xrealloc(nullptr, strlen(str) + 1);
	memcpy(dup, str, strlen(str) + 1);
	return dup;
}

char *trahrhe_rank_bound_to_c(__isl_keep isl_pw_qpolynomial *pwqp) {
	if (pwqp == nullptr) {
		return nullptr;
	}
	char *str = trahrhe_pw_qpolynomial_to_c_str(pwqp);
	if (str == nullptr) {
		return nullptr;
	}
	char *ctx = nullptr;
	char *first = strtok_r(str, ":", &ctx);
	if (first == nullptr) {
		free(str);
		return nullptr;
	}
	ctx = nullptr;
	strtok_r(first, "?", &ctx);
	char *res = trahrhe_strdup_or_null(strtok_r(nullptr, "?", &ctx));
	free(str);
	return res;
}

char *trahrhe_set_to_c_cond(__isl_keep isl_set *set) {
	if (set == nullptr) {
		return nullptr;
	}
	/* a fake piecewise polynomial (= 1) prints the constraints in C */
	isl_pw_qpolynomial *card = isl_set_card(isl_set_copy(set));
	if (card == nullptr) {
		return nullptr;
	}
	char *str = trahrhe_pw_qpolynomial_to_c_str(card);
	isl_pw_qpolynomial_free(card);
	if (str == nullptr) {
		return nullptr;
	}
	char *ctx = nullptr;
	char *res = trahrhe_strdup_or_null(strtok_r(str, "?", &ctx));
	free(str);
	return res;
}

/**************************************************************************
 *                  	   Public accessors
 ************************************************************************ */

size_t trahrhe_expr_list_size(const trahrhe_expr_list_t *list) {
	return list != nullptr ? list->n : 0;
}

const trahrhe_expr_t *trahrhe_expr_list_get(const trahrhe_expr_list_t *list,
											size_t i) {
	if (list == nullptr || i >= list->n) {
		return nullptr;
	}
	return list->exprs[i];
}

size_t trahrhe_expr_n_piece(const trahrhe_expr_t *expr) {
	return expr != nullptr ? expr->n : 0;
}

const trahrhe_expr_piece_t *trahrhe_expr_get_piece(const trahrhe_expr_t *expr,
												   size_t i) {
	if (expr == nullptr || i >= expr->n) {
		return nullptr;
	}
	return &expr->pieces[i];
}

__isl_give isl_pw_qpolynomial *
trahrhe_expr_piece_get_rank_min(const trahrhe_expr_piece_t *piece) {
	return piece != nullptr ? isl_pw_qpolynomial_copy(piece->rank_min)
							: nullptr;
}

__isl_give isl_pw_qpolynomial *
trahrhe_expr_piece_get_rank_max(const trahrhe_expr_piece_t *piece) {
	return piece != nullptr ? isl_pw_qpolynomial_copy(piece->rank_max)
							: nullptr;
}

__isl_give isl_set *
trahrhe_expr_piece_get_domain(const trahrhe_expr_piece_t *piece) {
	return piece != nullptr ? isl_set_copy(piece->domain) : nullptr;
}

__isl_give isl_set *
trahrhe_expr_piece_get_check(const trahrhe_expr_piece_t *piece) {
	return piece != nullptr ? isl_set_copy(piece->check) : nullptr;
}

const char *trahrhe_expr_piece_get_value(const trahrhe_expr_piece_t *piece) {
	return piece != nullptr ? piece->value : nullptr;
}

int trahrhe_expr_piece_get_degree(const trahrhe_expr_piece_t *piece) {
	if (piece == nullptr) {
		return -1;
	}
	return piece->value != nullptr ? 0 : piece->degree;
}

const char *trahrhe_expr_piece_get_coeff(const trahrhe_expr_piece_t *piece,
										 int k) {
	if (piece == nullptr || piece->value != nullptr || k < 0 ||
		k > piece->degree) {
		return nullptr;
	}
	return piece->coeffs[k];
}
