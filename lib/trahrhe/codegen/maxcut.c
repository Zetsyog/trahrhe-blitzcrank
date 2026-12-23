/**
 * @file
 * Maxcut header: the largest cross-section of the slices of a domain.
 *
 * Dim 0 of the domain (x1) is cut into slices of width t aligned on min(x1):
 * slice b holds x1min + b*t <= x1 < x1min + (b+1)*t. Each slice is crossed by
 * windows of height t along dim 1 (x2), at every position c:
 * c <= x2 < c + t. The header gives, for a slice, the largest number of
 * points in one window.
 *
 * The slice start s, the height t and the window position c are parameters
 * of the counted set, so the constraints stay affine and one header serves
 * every t: <name>_count(params, s, t, c) is the exact Ehrhart
 * quasi-polynomial of the window, and <name>(params, b, t) takes its maximum
 * over c with a loop. The loop makes the result exact; a bound computed by
 * barvinok (isl_pw_qpolynomial_bound) can be below the maximum.
 *
 * A window starting below min(x2) holds no more points than the one starting
 * at min(x2), so c ranges over [min(x2), max(x2)].
 */

#include <stdlib.h>
#include <string.h>

#include <isl/constraint.h>
#include <isl/local_space.h>
#include <isl/space.h>

#include <trahrhe/codegen/codegen.h>
#include <trahrhe/codegen/internal.h>
#include <trahrhe/codegen/isl_c.h>
#include <trahrhe/count/count.h>
#include <trahrhe/util.h>

/**
 * @brief Names of the generated header that must not collide with the domain's
 */
enum {
	MC_S,	 /**< slice start */
	MC_T,	 /**< width of the slices and height of the windows */
	MC_C,	 /**< window position */
	MC_B,	 /**< slice index */
	MC_M,	 /**< running maximum */
	MC_V,	 /**< count of one window */
	MC_X1,	 /**< min(x1) */
	MC_LO,	 /**< min(x2) */
	MC_HI,	 /**< max(x2) */
	MC_NAMES /**< number of names */
};

static const char *const mc_base[MC_NAMES] = {
	"s", "t", "c", "b", "m", "v", "x1min", "x2min", "x2max"};

static bool name_in_set(__isl_keep isl_set *set, enum isl_dim_type type,
						const char *name) {
	isl_size n = isl_set_dim(set, type);
	for (isl_size i = 0; i < n; i++) {
		const char *d = isl_set_get_dim_name(set, type, i);
		if (d != nullptr && strcmp(d, name) == 0) {
			return true;
		}
	}
	return false;
}

/**
 * @brief Every name of mc_base, with '_' appended until it is neither a dim nor
 * a parameter of `set` nor an earlier name.
 * @param set The domain.
 * @param names Filled with the names, malloc'd.
 */
static void fresh_names(__isl_keep isl_set *set, char *names[MC_NAMES]) {
	for (int i = 0; i < MC_NAMES; i++) {
		char *name = trahrhe_asprintf("%s", mc_base[i]);
		for (;;) {
			bool used = name_in_set(set, isl_dim_param, name) ||
						name_in_set(set, isl_dim_set, name);
			for (int j = 0; j < i && !used; j++) {
				used = strcmp(names[j], name) == 0;
			}
			if (!used) {
				break;
			}
			char *longer = trahrhe_asprintf("%s_", name);
			free(name);
			name = longer;
		}
		names[i] = name;
	}
}

/**
 * @brief coef_x * x + coef_p * p + coef_q * q + cst >= 0, x a dim, p and q
 * params (q < 0: none)
 * @param set The set, taken.
 * @param x Position of the dim, < 0 for none.
 * @param coef_x Coefficient of x.
 * @param p Position of the param p.
 * @param coef_p Coefficient of p.
 * @param q Position of the param q, < 0 for none.
 * @param coef_q Coefficient of q.
 * @param cst Constant term.
 * @return The set with the constraint, NULL on error.
 */
static __isl_give isl_set *add_ineq(__isl_take isl_set *set, int x, int coef_x,
									int p, int coef_p, int q, int coef_q,
									int cst) {
	isl_local_space *ls = isl_local_space_from_space(isl_set_get_space(set));
	isl_constraint *c = isl_constraint_alloc_inequality(ls);
	if (x >= 0) {
		c = isl_constraint_set_coefficient_si(c, isl_dim_set, x, coef_x);
	}
	c = isl_constraint_set_coefficient_si(c, isl_dim_param, p, coef_p);
	if (q >= 0) {
		c = isl_constraint_set_coefficient_si(c, isl_dim_param, q, coef_q);
	}
	c = isl_constraint_set_constant_si(c, cst);
	return isl_set_add_constraint(set, c);
}

/**
 * @brief The points of the domain in the window at c of the slice starting at
 * s, with params [domain params..., s, t, c]
 * @param dom The domain.
 * @param names Names of the generated header (see fresh_names()).
 * @return The window set, NULL on error.
 */
static __isl_give isl_set *window_set(__isl_keep isl_set *dom,
									  char *const names[MC_NAMES]) {
	isl_size np = isl_set_dim(dom, isl_dim_param);
	if (np < 0) {
		return nullptr;
	}
	const int s = np, t = np + 1, c = np + 2;
	isl_set *w = isl_set_add_dims(isl_set_copy(dom), isl_dim_param, 3);
	w = isl_set_set_dim_name(w, isl_dim_param, s, names[MC_S]);
	w = isl_set_set_dim_name(w, isl_dim_param, t, names[MC_T]);
	w = isl_set_set_dim_name(w, isl_dim_param, c, names[MC_C]);
	w = add_ineq(w, -1, 0, t, 1, -1, 0, -1); /* t >= 1 */
	w = add_ineq(w, 0, 1, s, -1, -1, 0, 0);	 /* x1 >= s */
	w = add_ineq(w, 0, -1, s, 1, t, 1, -1);	 /* x1 <= s + t - 1 */
	w = add_ineq(w, 1, 1, c, -1, -1, 0, 0);	 /* x2 >= c */
	w = add_ineq(w, 1, -1, c, 1, t, 1, -1);	 /* x2 <= c + t - 1 */
	return w;
}

static void emit_macros(FILE *f) {
	fprintf(f, "#ifndef floord\n"
			   "#define floord(n, d) (((n) < 0) ? -((-(n) + (d) - 1) / (d)) : "
			   "(n) / (d))\n"
			   "#endif\n"
			   "#ifndef ceild\n"
			   "#define ceild(n, d) (((n) < 0) ? -((-(n)) / (d)) : ((n) + (d) "
			   "- 1) / (d))\n"
			   "#endif\n"
			   "#ifndef max\n"
			   "#define max(x, y) ((x) > (y) ? (x) : (y))\n"
			   "#endif\n"
			   "#ifndef min\n"
			   "#define min(x, y) ((x) < (y) ? (x) : (y))\n"
			   "#endif\n\n");
}

/**
 * @brief min or max of dim `pos` of dom
 * @param dom The domain.
 * @param pos Position of the dim.
 * @param is_max true for the max, false for the min.
 * @return The extremum, NULL on error or (after a message) when unbounded.
 */
static __isl_give isl_pw_aff *dim_extremum(__isl_keep isl_set *dom, int pos,
										   bool is_max) {
	isl_pw_aff *pa = is_max ? isl_set_dim_max(isl_set_copy(dom), pos)
							: isl_set_dim_min(isl_set_copy(dom), pos);
	if (pa == nullptr) {
		return nullptr;
	}
	if (isl_pw_aff_involves_nan(pa) != isl_bool_false) {
		fprintf(stderr, "Error: dim %d of the domain has no %s\n", pos,
				is_max ? "upper bound" : "lower bound");
		isl_pw_aff_free(pa);
		return nullptr;
	}
	return pa;
}

static int emit_count(FILE *f, const char *name, __isl_keep isl_set *dom,
					  __isl_keep isl_set *window, char *const names[MC_NAMES]) {
	isl_pw_qpolynomial *count = trahrhe_set_card(isl_set_copy(window));
	trahrhe_c_pieces_t pieces;
	int rc = trahrhe_pw_qp_to_c_pieces(count, &pieces);
	isl_pw_qpolynomial_free(count);
	if (rc != 0) {
		fprintf(stderr, "Error %s: failed to count the windows\n", name);
		return -1;
	}

	isl_size np = isl_set_dim(dom, isl_dim_param);
	fprintf(f,
			"/* Points of the domain with %s <= %s < %s + %s and "
			"%s <= %s < %s + %s */\n"
			"static inline long int %s_count(",
			names[MC_S], isl_set_get_dim_name(dom, isl_dim_set, 0), names[MC_S],
			names[MC_T], names[MC_C], isl_set_get_dim_name(dom, isl_dim_set, 1),
			names[MC_C], names[MC_T], name);
	trahrhe_emit_names(f, dom, isl_dim_param, 0, np, ", ", "long int ", false);
	fprintf(f, "%slong int %s, long int %s, long int %s)\n{\n",
			np > 0 ? ", " : "", names[MC_S], names[MC_T], names[MC_C]);
	bool returned = false;
	for (size_t i = 0; i < pieces.n && !returned; i++) {
		if (pieces.p[i].cond == nullptr) {
			fprintf(f, "\treturn %s;\n", pieces.p[i].value);
			returned = true;
		} else {
			fprintf(f, "\tif (%s)\n\t\treturn %s;\n", pieces.p[i].cond,
					pieces.p[i].value);
		}
	}
	if (!returned) {
		fprintf(f, "\treturn 0;\n");
	}
	fprintf(f, "}\n\n");
	trahrhe_c_pieces_clear(&pieces);
	return 0;
}

static int emit_max(FILE *f, const char *name, __isl_keep isl_set *dom,
					char *const names[MC_NAMES]) {
	isl_pw_aff *x1min = dim_extremum(dom, 0, false);
	isl_pw_aff *lo = dim_extremum(dom, 1, false);
	isl_pw_aff *hi = dim_extremum(dom, 1, true);
	int rc = -1;
	if (x1min == nullptr || lo == nullptr || hi == nullptr) {
		goto out;
	}

	isl_size np = isl_set_dim(dom, isl_dim_param);
	fprintf(f,
			"/* Largest %s_count over the windows of slice %s, the slice of "
			"width %s\n"
			" * starting at %s = min(%s) + %s * %s. Exact: the maximum is "
			"taken over every\n"
			" * window position %s in [min(%s), max(%s)]. */\n"
			"static inline long int %s(",
			name, names[MC_B], names[MC_T], names[MC_S],
			isl_set_get_dim_name(dom, isl_dim_set, 0), names[MC_B], names[MC_T],
			names[MC_C], isl_set_get_dim_name(dom, isl_dim_set, 1),
			isl_set_get_dim_name(dom, isl_dim_set, 1), name);
	trahrhe_emit_names(f, dom, isl_dim_param, 0, np, ", ", "long int ", false);
	fprintf(f, "%slong int %s, long int %s)\n{\n", np > 0 ? ", " : "",
			names[MC_B], names[MC_T]);
	fprintf(f, "\tlong int %s, %s, %s;\n", names[MC_X1], names[MC_LO],
			names[MC_HI]);
	if (trahrhe_emit_assign(f, 1, names[MC_X1], x1min) != 0 ||
		trahrhe_emit_assign(f, 1, names[MC_LO], lo) != 0 ||
		trahrhe_emit_assign(f, 1, names[MC_HI], hi) != 0) {
		goto out;
	}
	fprintf(f,
			"\tlong int %s = %s + %s * %s;\n"
			"\tlong int %s = 0;\n"
			"\tfor (long int %s = %s; %s <= %s; %s++) {\n"
			"\t\tlong int %s = %s_count(",
			names[MC_S], names[MC_X1], names[MC_B], names[MC_T], names[MC_M],
			names[MC_C], names[MC_LO], names[MC_C], names[MC_HI], names[MC_C],
			names[MC_V], name);
	trahrhe_emit_names(f, dom, isl_dim_param, 0, np, ", ", "", false);
	fprintf(f,
			"%s%s, %s, %s);\n"
			"\t\tif (%s > %s)\n"
			"\t\t\t%s = %s;\n"
			"\t}\n"
			"\treturn %s;\n"
			"}\n",
			np > 0 ? ", " : "", names[MC_S], names[MC_T], names[MC_C],
			names[MC_V], names[MC_M], names[MC_M], names[MC_V], names[MC_M]);
	rc = 0;
out:
	isl_pw_aff_free(x1min);
	isl_pw_aff_free(lo);
	isl_pw_aff_free(hi);
	return rc;
}

int trahrhe_codegen_maxcut(__isl_keep isl_set *dom, const char *name, FILE *f) {
	isl_size nb_var = isl_set_dim(dom, isl_dim_set);
	if (nb_var < 2) {
		fprintf(stderr,
				"Error %s: the domain needs at least 2 dimensions (slices "
				"along the first, windows along the second)\n",
				name);
		return -1;
	}
	char *names[MC_NAMES];
	fresh_names(dom, names);
	isl_set *window = window_set(dom, names);

	int rc = -1;
	if (window != nullptr) {
		fprintf(f, "/* Largest cross-section of the slices of the domain, "
				   "generated by trahrhe. */\n\n");
		emit_macros(f);
		rc = emit_count(f, name, dom, window, names);
		if (rc == 0) {
			rc = emit_max(f, name, dom, names);
		}
	}

	isl_set_free(window);
	for (int i = 0; i < MC_NAMES; i++) {
		free(names[i]);
	}
	return rc;
}
