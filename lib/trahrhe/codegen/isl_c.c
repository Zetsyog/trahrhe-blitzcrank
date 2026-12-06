#if !defined(__cplusplus) &&                                                   \
	!(defined(__STDC_VERSION__) && (__STDC_VERSION__ >= 202300L))
#ifndef nullptr
#define nullptr NULL
#endif
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <isl/ast_build.h>
#include <isl/printer.h>
#include <isl/space.h>

#include <trahrhe/codegen/isl_c.h>

static char *dup_range(const char *start, size_t len) {
	char *res = malloc(len + 1);
	if (res == nullptr) {
		fprintf(stderr, "Error: allocation failed\n");
		exit(EXIT_FAILURE);
	}
	memcpy(res, start, len);
	res[len] = '\0';
	return res;
}

static __isl_give isl_printer *c_printer(isl_ctx *ctx) {
	return isl_printer_set_output_format(isl_printer_to_str(ctx), ISL_FORMAT_C);
}

static char *printer_take_str(__isl_take isl_printer *p, const char *what) {
	char *str = p != nullptr ? isl_printer_get_str(p) : nullptr;
	isl_printer_free(p);
	if (str == nullptr) {
		fprintf(stderr, "Error: failed to print %s as C\n", what);
	}
	return str;
}

char *trahrhe_qp_to_c(__isl_keep isl_qpolynomial *qp) {
	if (qp == nullptr) {
		return nullptr;
	}
	isl_printer *p = c_printer(isl_qpolynomial_get_ctx(qp));
	p = isl_printer_print_qpolynomial(p, qp);
	return printer_take_str(p, "a quasi-polynomial");
}

char *trahrhe_fold_to_c(__isl_keep isl_qpolynomial_fold *fold) {
	if (fold == nullptr) {
		return nullptr;
	}
	isl_printer *p = c_printer(isl_qpolynomial_fold_get_ctx(fold));
	p = isl_printer_print_qpolynomial_fold(p, fold);
	return printer_take_str(p, "a quasi-polynomial fold");
}

char *trahrhe_set_to_c(__isl_keep isl_set *set) {
	if (set == nullptr) {
		return nullptr;
	}
	/* what isl's print_set_c prints for these two cases, which the
	 * wrapper below cannot show (no piece / no condition) */
	isl_size n = isl_set_n_basic_set(set);
	if (n < 0) {
		return nullptr;
	}
	if (n == 0) {
		return dup_range("0", 1);
	}
	isl_bool universe = isl_set_plain_is_universe(set);
	if (universe < 0) {
		return nullptr;
	}
	if (universe) {
		return dup_range("", 0);
	}

	/* "(" <set> ") ? (1) : 0" */
	isl_qpolynomial *one =
		isl_qpolynomial_one_on_domain(isl_set_get_space(set));
	isl_pw_qpolynomial *wrap = isl_pw_qpolynomial_alloc(isl_set_copy(set), one);
	isl_printer *p = c_printer(isl_set_get_ctx(set));
	p = isl_printer_print_pw_qpolynomial(p, wrap);
	isl_pw_qpolynomial_free(wrap);
	char *str = printer_take_str(p, "a set");
	if (str == nullptr) {
		return nullptr;
	}

	static const char prefix[] = "(";
	static const char suffix[] = ") ? (1) : 0";
	size_t len = strlen(str);
	size_t lp = sizeof(prefix) - 1, ls = sizeof(suffix) - 1;
	if (len < lp + ls || strncmp(str, prefix, lp) != 0 ||
		strcmp(str + len - ls, suffix) != 0) {
		fprintf(stderr, "Error: unexpected isl C output for a set: %s\n", str);
		free(str);
		return nullptr;
	}
	char *res = dup_range(str + lp, len - lp - ls);
	free(str);
	return res;
}

void trahrhe_c_pieces_clear(trahrhe_c_pieces_t *pieces) {
	if (pieces == nullptr) {
		return;
	}
	for (size_t i = 0; i < pieces->n; i++) {
		free(pieces->p[i].cond);
		free(pieces->p[i].value);
	}
	free(pieces->p);
	pieces->n = 0;
	pieces->p = nullptr;
}

static void pieces_push(trahrhe_c_pieces_t *out, char *cond, char *value) {
	trahrhe_c_piece_t *p = realloc(out->p, (out->n + 1) * sizeof(*p));
	if (p == nullptr) {
		fprintf(stderr, "Error: allocation failed\n");
		exit(EXIT_FAILURE);
	}
	out->p = p;
	out->p[out->n].cond = cond;
	out->p[out->n].value = value;
	out->n++;
}

/**
 * @brief Append (cond, value) of one piece; takes set and the printed value.
 * @param out The pieces.
 * @param set Domain of the piece.
 * @param value The printed value, NULL on error.
 * @return isl_stat_ok, or isl_stat_error if set or value cannot be printed.
 */
static isl_stat push_piece(trahrhe_c_pieces_t *out, __isl_take isl_set *set,
						   char *value) {
	char *cond = trahrhe_set_to_c(set);
	isl_set_free(set);
	if (cond == nullptr || value == nullptr) {
		free(cond);
		free(value);
		return isl_stat_error;
	}
	pieces_push(out, cond, value);
	return isl_stat_ok;
}

static isl_stat qp_piece(__isl_take isl_set *set,
						 __isl_take isl_qpolynomial *qp, void *user) {
	char *value = trahrhe_qp_to_c(qp);
	isl_qpolynomial_free(qp);
	return push_piece(user, set, value);
}

static isl_stat fold_piece(__isl_take isl_set *set,
						   __isl_take isl_qpolynomial_fold *fold, void *user) {
	char *value = trahrhe_fold_to_c(fold);
	isl_qpolynomial_fold_free(fold);
	return push_piece(user, set, value);
}

/**
 * @brief As print_pw_qpolynomial_c / print_pw_qpolynomial_fold_c: no piece ->
 * "0", a single piece on the universe -> its value alone.
 * @param out The pieces.
 * @param stat Result of the foreach_piece that filled out.
 * @return 0 on success, -1 on error (and *out is empty).
 */
static int finish_pieces(trahrhe_c_pieces_t *out, isl_stat stat) {
	if (stat < 0) {
		trahrhe_c_pieces_clear(out);
		return -1;
	}
	if (out->n == 0) {
		pieces_push(out, nullptr, dup_range("0", 1));
	} else if (out->n == 1 && out->p[0].cond[0] == '\0') {
		free(out->p[0].cond);
		out->p[0].cond = nullptr;
	}
	return 0;
}

int trahrhe_pw_qp_to_c_pieces(__isl_keep isl_pw_qpolynomial *pwqp,
							  trahrhe_c_pieces_t *out) {
	out->n = 0;
	out->p = nullptr;
	if (pwqp == nullptr) {
		return -1;
	}
	return finish_pieces(
		out, isl_pw_qpolynomial_foreach_piece(pwqp, &qp_piece, out));
}

int trahrhe_pw_fold_to_c_pieces(__isl_keep isl_pw_qpolynomial_fold *pwf,
								trahrhe_c_pieces_t *out) {
	out->n = 0;
	out->p = nullptr;
	if (pwf == nullptr) {
		return -1;
	}
	return finish_pieces(
		out, isl_pw_qpolynomial_fold_foreach_piece(pwf, &fold_piece, out));
}

/**
 * @brief "{ " <body> " }" of pwqp printed in isl format, after the parameters
 * @param pwqp The piecewise quasi-polynomial.
 * @return The body, malloc'd, NULL on error.
 */
static char *isl_body(__isl_take isl_pw_qpolynomial *pwqp) {
	char *str = isl_pw_qpolynomial_to_str(pwqp);
	isl_pw_qpolynomial_free(pwqp);
	if (str == nullptr) {
		return nullptr;
	}
	const char *open = strstr(str, "{ ");
	size_t len = strlen(str);
	if (open == nullptr || len < 2 || strcmp(str + len - 2, " }") != 0 ||
		open + 2 > str + len - 2) {
		fprintf(stderr, "Error: unexpected isl output: %s\n", str);
		free(str);
		return nullptr;
	}
	char *res = dup_range(open + 2, (size_t)(str + len - 2 - (open + 2)));
	free(str);
	return res;
}

static __isl_give isl_pw_qpolynomial *
one_piece(__isl_take isl_set *set, __isl_take isl_qpolynomial *qp) {
	return isl_pw_qpolynomial_alloc(set, qp);
}

/**
 * @brief Condition of a piece in isl format: what print_disjuncts adds after
 * the value, i.e. the body of (set, 1) minus the body of (universe, 1) and
 * " : ".
 * @param set Domain of the piece.
 * @return The condition, malloc'd, "" for the universe, NULL on error.
 */
static char *isl_cond(__isl_keep isl_set *set) {
	isl_size n = isl_set_n_basic_set(set);
	isl_bool universe = isl_set_plain_is_universe(set);
	if (n < 0 || universe < 0) {
		return nullptr;
	}
	if (universe) {
		return dup_range("", 0);
	}
	if (n == 0) {
		return dup_range("false", 5);
	}
	isl_space *space = isl_set_get_space(set);
	char *with = isl_body(
		one_piece(isl_set_copy(set),
				  isl_qpolynomial_one_on_domain(isl_space_copy(space))));
	char *without = isl_body(
		one_piece(isl_set_universe(isl_space_copy(space)),
				  isl_qpolynomial_one_on_domain(isl_space_copy(space))));
	isl_space_free(space);
	char *res = nullptr;
	if (with != nullptr && without != nullptr) {
		size_t lw = strlen(without);
		if (strncmp(with, without, lw) == 0 &&
			strncmp(with + lw, " : ", 3) == 0) {
			res = dup_range(with + lw + 3, strlen(with + lw + 3));
		} else {
			fprintf(stderr, "Error: unexpected isl output for a set: %s\n",
					with);
		}
	}
	free(with);
	free(without);
	return res;
}

static isl_stat isl_piece(__isl_take isl_set *set,
						  __isl_take isl_qpolynomial *qp, void *user) {
	char *cond = isl_cond(set);
	char *value =
		isl_body(one_piece(isl_set_universe(isl_set_get_space(set)), qp));
	isl_set_free(set);
	if (cond == nullptr || value == nullptr) {
		free(cond);
		free(value);
		return isl_stat_error;
	}
	pieces_push(user, cond, value);
	return isl_stat_ok;
}

int trahrhe_pw_qp_to_isl_pieces(__isl_keep isl_pw_qpolynomial *pwqp,
								trahrhe_c_pieces_t *out) {
	out->n = 0;
	out->p = nullptr;
	if (pwqp == nullptr) {
		return -1;
	}
	isl_size n = isl_pw_qpolynomial_n_piece(pwqp);
	if (n < 0) {
		return -1;
	}
	if (n == 0) {
		char *value = isl_body(isl_pw_qpolynomial_copy(pwqp));
		if (value == nullptr) {
			return -1;
		}
		pieces_push(out, nullptr, value);
		return 0;
	}
	return finish_pieces(
		out, isl_pw_qpolynomial_foreach_piece(pwqp, &isl_piece, out));
}

__isl_give isl_ast_expr *trahrhe_pw_aff_to_ast(__isl_keep isl_pw_aff *pa) {
	if (pa == nullptr) {
		return nullptr;
	}
	isl_set *domain = isl_pw_aff_domain(isl_pw_aff_copy(pa));
	isl_ast_build *build = isl_ast_build_from_context(domain);
	isl_ast_expr *expr =
		isl_ast_build_expr_from_pw_aff(build, isl_pw_aff_copy(pa));
	isl_ast_build_free(build);
	return expr;
}
