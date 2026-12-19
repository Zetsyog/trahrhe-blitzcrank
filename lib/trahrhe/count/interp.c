/**
 * @file
 * Parametric counting by interpolation, with isl only (see count.h)
 *
 * For a basic set S(p) with params p (m of them), lifted so that its divs are
 * plain vars (each div is a function of the other vars, so the count does not
 * change):
 *
 *  - isl_basic_set_compute_vertices splits the params space into chambers
 *    (cells), on each of which the vertices of S(p) are fixed affine functions
 *    of p;
 *  - on a (closed) cell, the count is a polynomial of degree <= dim S on each
 *    class of p modulo q, where q_j is the lcm of the denominators of the
 *    coefficients of p_j in the vertices: shifting p_j by q_j moves every
 *    vertex by an integer vector, which keeps the fractional parts of the
 *    vertices, the only thing the coefficients of the count depend on;
 *  - such a polynomial of degree <= d is given exactly by its values on a
 *    simplex lattice c + sum a_j u_j (sum a_j <= d) of the class: Newton
 *    forward differences, no linear system to solve. The values are counts
 *    of fixed instances of S;
 *  - the classes are put together with Lagrange indicators of p_j mod q_j,
 *    i.e. floor terms, like barvinok's periodic coefficients.
 *
 * A cell with equalities on p is handled on its free params, the others
 * following them. A cell in which no lattice fits is split into its points
 * when it has few of them; otherwise counting fails (NULL).
 *
 * The count of a fixed instance is enumerated when its bounding box is small.
 * Otherwise its first var becomes a param and the count is the sum, over the
 * range of that var, of the (one param) quasi-polynomial counted recursively.
 */
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <isl/aff.h>
#include <isl/constraint.h>
#include <isl/ilp.h>
#include <isl/local_space.h>
#include <isl/map.h>
#include <isl/point.h>
#include <isl/polynomial.h>
#include <isl/set.h>
#include <isl/space.h>
#include <isl/val.h>
#include <isl/vertices.h>

#include <trahrhe/count/count.h>

/* fixed instances are enumerated when the bounding box of their vars but the
 * last has at most this many points (isl counts the last var at once) */
#define INTERP_ENUM_LIMIT 200000.0
/* cells without a lattice are split into their points up to this many */
#define INTERP_POINT_PIECES_LIMIT 256
/* residue classes per cell */
#define INTERP_MAX_CLASSES 1024
/* lattice points per class */
#define INTERP_MAX_SAMPLES 50000
/* largest period of a param */
#define INTERP_MAX_PERIOD 1024

static bool interp_debug(void) {
	static int debug = -1;
	if (debug < 0) {
		const char *env = getenv("TRAHRHE_INTERP_DEBUG");
		debug = env != NULL && *env != '\0' && strcmp(env, "0") != 0;
	}
	return debug;
}

static void interp_error(const char *what) {
	fprintf(stderr, "Error: interpolation counter: %s\n", what);
}

/* ------------------------------------------------------------------------ */
/* Rational matrices                                                        */
/* ------------------------------------------------------------------------ */

typedef struct {
	int rows, cols;
	isl_val **v; /* row-major */
} qmat_t;

#define QM(M, i, j) ((M)->v[(size_t)(i) * (size_t)(M)->cols + (size_t)(j)])

static int qmat_init(qmat_t *mat, isl_ctx *ctx, int rows, int cols) {
	mat->rows = rows;
	mat->cols = cols;
	size_t n = (size_t)rows * (size_t)cols;
	mat->v = calloc(n > 0 ? n : 1, sizeof(isl_val *));
	if (mat->v == NULL) {
		return -1;
	}
	for (size_t i = 0; i < n; i++) {
		mat->v[i] = isl_val_zero(ctx);
	}
	return 0;
}

static void qmat_clear(qmat_t *mat) {
	if (mat->v == NULL) {
		return;
	}
	for (size_t i = 0; i < (size_t)mat->rows * (size_t)mat->cols; i++) {
		isl_val_free(mat->v[i]);
	}
	free(mat->v);
	mat->v = NULL;
}

/**
 * @brief Reduced row echelon form, pivots among the first `npiv` columns.
 * @param pivot_col pivot_col[r] is the pivot column of row r < rank.
 * @return The rank.
 */
static int qmat_rref(qmat_t *mat, int npiv, int *pivot_col) {
	int r = 0;
	for (int col = 0; col < npiv && r < mat->rows; col++) {
		int sel = -1;
		for (int i = r; i < mat->rows; i++) {
			if (!isl_val_is_zero(QM(mat, i, col))) {
				sel = i;
				break;
			}
		}
		if (sel < 0) {
			continue;
		}
		for (int k = 0; k < mat->cols; k++) {
			isl_val *tmp = QM(mat, sel, k);
			QM(mat, sel, k) = QM(mat, r, k);
			QM(mat, r, k) = tmp;
		}
		isl_val *inv = isl_val_inv(isl_val_copy(QM(mat, r, col)));
		for (int k = 0; k < mat->cols; k++) {
			QM(mat, r, k) = isl_val_mul(QM(mat, r, k), isl_val_copy(inv));
		}
		isl_val_free(inv);
		for (int i = 0; i < mat->rows; i++) {
			if (i == r || isl_val_is_zero(QM(mat, i, col))) {
				continue;
			}
			isl_val *f = isl_val_copy(QM(mat, i, col));
			for (int k = 0; k < mat->cols; k++) {
				QM(mat, i, k) = isl_val_sub(
					QM(mat, i, k),
					isl_val_mul(isl_val_copy(f), isl_val_copy(QM(mat, r, k))));
			}
			isl_val_free(f);
		}
		if (pivot_col != NULL) {
			pivot_col[r] = col;
		}
		r++;
	}
	return r;
}

static long lcm_long(long a, long b) {
	long x = a, y = b;
	while (y != 0) {
		long t = x % y;
		x = y;
		y = t;
	}
	return a / x * b;
}

/* denominator of a rational val, as a long (0 on error or overflow) */
static long val_den(__isl_keep isl_val *v) {
	isl_val *den = isl_val_get_den_val(v);
	long res = 0;
	if (den != NULL && isl_val_is_int(den)) {
		res = isl_val_get_num_si(den);
	}
	isl_val_free(den);
	return res;
}

/* ------------------------------------------------------------------------ */
/* Sets of param values ("psets"): sets with one set dim per param          */
/* ------------------------------------------------------------------------ */

static __isl_give isl_space *pset_space(__isl_keep isl_space *params) {
	isl_size m = isl_space_dim(params, isl_dim_param);
	isl_space *sp = isl_space_set_alloc(isl_space_get_ctx(params), 0, m);
	for (int j = 0; j < m; j++) {
		const char *name = isl_space_get_dim_name(params, isl_dim_param, j);
		if (name != NULL) {
			sp = isl_space_set_dim_name(sp, isl_dim_set, j, name);
		}
	}
	return sp;
}

/**
 * @brief The integer basic set with the constraints of `b`, whose dims of
 * type `from` become the dims of type `to` of `space`.
 */
static __isl_give isl_basic_set *
transfer_constraints(__isl_keep isl_basic_set *b, enum isl_dim_type from,
					 __isl_keep isl_space *space, enum isl_dim_type to) {
	isl_size n = isl_basic_set_dim(b, from);
	isl_size ndiv = isl_basic_set_dim(b, isl_dim_div);
	if (n < 0 || ndiv != 0) {
		interp_error("unexpected divs in a cell");
		return NULL;
	}
	isl_local_space *ls = isl_local_space_from_space(isl_space_copy(space));
	isl_basic_set *res = isl_basic_set_universe(isl_space_copy(space));
	isl_constraint_list *list = isl_basic_set_get_constraint_list(b);
	isl_size nc = isl_constraint_list_n_constraint(list);
	for (int i = 0; i < nc; i++) {
		isl_constraint *c = isl_constraint_list_get_at(list, i);
		isl_constraint *t =
			isl_constraint_is_equality(c)
				? isl_constraint_alloc_equality(isl_local_space_copy(ls))
				: isl_constraint_alloc_inequality(isl_local_space_copy(ls));
		for (int j = 0; j < n; j++) {
			t = isl_constraint_set_coefficient_val(
				t, to, j, isl_constraint_get_coefficient_val(c, from, j));
		}
		t = isl_constraint_set_constant_val(t,
											isl_constraint_get_constant_val(c));
		res = isl_basic_set_add_constraint(res, t);
		isl_constraint_free(c);
	}
	isl_constraint_list_free(list);
	isl_local_space_free(ls);
	return res;
}

static __isl_give isl_set *pset_to_params(__isl_take isl_set *pset,
										  __isl_keep isl_space *params) {
	isl_set *res = isl_set_empty(isl_space_copy(params));
	isl_basic_set_list *list = isl_set_get_basic_set_list(pset);
	isl_size n = isl_basic_set_list_n_basic_set(list);
	if (n < 0) {
		isl_set_free(res);
		res = NULL;
	}
	for (int i = 0; i < n && res != NULL; i++) {
		isl_basic_set *b = isl_basic_set_list_get_at(list, i);
		isl_basic_set *t =
			transfer_constraints(b, isl_dim_set, params, isl_dim_param);
		isl_basic_set_free(b);
		if (t == NULL) {
			isl_set_free(res);
			res = NULL;
			break;
		}
		res = isl_set_union(res, isl_set_from_basic_set(t));
	}
	isl_basic_set_list_free(list);
	isl_set_free(pset);
	return isl_set_coalesce(res);
}

/* { c : c + w in s } */
static __isl_give isl_set *pset_translate(__isl_take isl_set *s,
										  isl_val *const *w, int m) {
	isl_space *sp = isl_set_get_space(s);
	isl_multi_aff *ma = isl_multi_aff_identity(isl_space_map_from_set(sp));
	for (int k = 0; k < m; k++) {
		isl_aff *aff = isl_multi_aff_get_at(ma, k);
		aff = isl_aff_add_constant_val(aff, isl_val_copy(w[k]));
		ma = isl_multi_aff_set_at(ma, k, aff);
	}
	return isl_set_preimage_multi_aff(s, ma);
}

/* a point of the non-empty pset s, lexmin in the coordinates that are
 * bounded below (keeps the counts at the lattice points small) */
static __isl_give isl_point *small_point(__isl_take isl_set *s) {
	isl_size m = isl_set_dim(s, isl_dim_set);
	for (int j = 0; j < m; j++) {
		isl_val *v = isl_set_dim_min_val(isl_set_copy(s), j);
		if (v != NULL && isl_val_is_int(v)) {
			s = isl_set_fix_val(s, isl_dim_set, j, v);
		} else {
			isl_val_free(v);
		}
	}
	return isl_set_sample_point(s);
}

static __isl_give isl_point *pset_point(__isl_keep isl_space *space,
										isl_val *const *p, int m) {
	isl_point *pnt = isl_point_zero(isl_space_copy(space));
	for (int j = 0; j < m; j++) {
		pnt = isl_point_set_coordinate_val(pnt, isl_dim_set, j,
										   isl_val_copy(p[j]));
	}
	return pnt;
}

static __isl_give isl_point *params_point(__isl_keep isl_space *params,
										  isl_val *const *p, int m) {
	isl_point *pnt = isl_point_zero(isl_space_copy(params));
	for (int j = 0; j < m; j++) {
		pnt = isl_point_set_coordinate_val(pnt, isl_dim_param, j,
										   isl_val_copy(p[j]));
	}
	return pnt;
}

/* ------------------------------------------------------------------------ */
/* Counts of fixed instances                                                */
/* ------------------------------------------------------------------------ */

/**
 * @brief Number of integer points of a set without params.
 * @param s The set, taken.
 * @return The count, NULL on error.
 */
static __isl_give isl_val *count_fixed(__isl_take isl_set *s) {
	if (s == NULL) {
		return NULL;
	}
	isl_ctx *ctx = isl_set_get_ctx(s);
	isl_bool empty = isl_set_is_empty(s);
	if (empty < 0) {
		isl_set_free(s);
		return NULL;
	}
	if (empty) {
		isl_set_free(s);
		return isl_val_zero(ctx);
	}
	isl_size n = isl_set_dim(s, isl_dim_set);
	if (n == 0) {
		isl_set_free(s);
		return isl_val_one(ctx);
	}

	double size = 1;
	long lo0 = 0, hi0 = 0;
	for (int i = 0; i < n; i++) {
		isl_val *lo = isl_set_dim_min_val(isl_set_copy(s), i);
		isl_val *hi = isl_set_dim_max_val(isl_set_copy(s), i);
		bool ok = lo != NULL && hi != NULL && isl_val_is_int(lo) &&
				  isl_val_is_int(hi);
		if (ok) {
			if (i < n - 1) {
				size *= isl_val_get_d(hi) - isl_val_get_d(lo) + 1;
			}
			if (i == 0) {
				lo0 = isl_val_get_num_si(lo);
				hi0 = isl_val_get_num_si(hi);
			}
		}
		isl_val_free(lo);
		isl_val_free(hi);
		if (!ok) {
			interp_error("unbounded set");
			isl_set_free(s);
			return NULL;
		}
	}

	if (n == 1 || size <= INTERP_ENUM_LIMIT) {
		isl_val *v = isl_set_count_val(s);
		isl_set_free(s);
		return v;
	}

	/* the first var as a param: sum of its count over its range */
	isl_set *t = isl_set_move_dims(s, isl_dim_param, 0, isl_dim_set, 0, 1);
	isl_pw_qpolynomial *f = trahrhe_set_card_interp(t);
	if (f == NULL) {
		return NULL;
	}
	isl_space *dom = isl_pw_qpolynomial_get_domain_space(f);
	isl_val *sum = isl_val_zero(ctx);
	for (long x = lo0; x <= hi0 && sum != NULL; x++) {
		isl_point *pnt = isl_point_zero(isl_space_copy(dom));
		pnt = isl_point_set_coordinate_val(pnt, isl_dim_param, 0,
										   isl_val_int_from_si(ctx, x));
		sum = isl_val_add(
			sum, isl_pw_qpolynomial_eval(isl_pw_qpolynomial_copy(f), pnt));
	}
	isl_space_free(dom);
	isl_pw_qpolynomial_free(f);
	return sum;
}

/* number of integer points of b (m params) at params p */
static __isl_give isl_val *count_at(__isl_keep isl_basic_set *b,
									isl_val *const *p, int m) {
	isl_set *s = isl_set_from_basic_set(isl_basic_set_copy(b));
	for (int j = 0; j < m; j++) {
		s = isl_set_fix_val(s, isl_dim_param, j, isl_val_copy(p[j]));
	}
	s = isl_set_project_out(s, isl_dim_param, 0, m);
	return count_fixed(s);
}

/* ------------------------------------------------------------------------ */
/* Simplex lattice: multi-indices a (f of them) with sum a <= d             */
/* ------------------------------------------------------------------------ */

typedef struct {
	int f, d, n; /* n multi-indices of length f */
	int *a;		 /* n * f, lexicographic order */
	long *count; /* count[k * (d + 1) + s]: tuples of length k, sum <= s */
} simplex_t;

#define SX_A(S, i) (&(S)->a[(size_t)(i) * (size_t)(S)->f])

static long sx_count(const simplex_t *sx, int k, int s) {
	return sx->count[(size_t)k * (size_t)(sx->d + 1) + (size_t)s];
}

static int sx_rank(const simplex_t *sx, const int *a) {
	long r = 0;
	int s = sx->d;
	for (int i = 0; i < sx->f; i++) {
		for (int x = 0; x < a[i]; x++) {
			r += sx_count(sx, sx->f - i - 1, s - x);
		}
		s -= a[i];
	}
	return (int)r;
}

static void sx_fill(simplex_t *sx, int *cur, int i, int s, int *pos) {
	if (i == sx->f) {
		memcpy(SX_A(sx, *pos), cur, (size_t)sx->f * sizeof(int));
		(*pos)++;
		return;
	}
	for (int x = 0; x <= s; x++) {
		cur[i] = x;
		sx_fill(sx, cur, i + 1, s - x, pos);
	}
}

static void sx_clear(simplex_t *sx) {
	free(sx->a);
	free(sx->count);
}

static int sx_init(simplex_t *sx, int f, int d) {
	sx->f = f;
	sx->d = d;
	sx->a = NULL;
	sx->count = calloc((size_t)(f + 1) * (size_t)(d + 1), sizeof(long));
	if (sx->count == NULL) {
		return -1;
	}
	for (int k = 0; k <= f; k++) {
		for (int s = 0; s <= d; s++) {
			/* C(k + s, k) */
			long c = 1;
			for (int i = 1; i <= k; i++) {
				c = c * (s + i) / i;
				if (c > INTERP_MAX_SAMPLES) {
					c = INTERP_MAX_SAMPLES + 1;
					break;
				}
			}
			sx->count[(size_t)k * (size_t)(d + 1) + (size_t)s] = c;
		}
	}
	long n = sx_count(sx, f, d);
	if (n > INTERP_MAX_SAMPLES) {
		sx_clear(sx);
		return -1;
	}
	sx->n = (int)n;
	sx->a = calloc((size_t)n * (size_t)(f > 0 ? f : 1), sizeof(int));
	int *cur = calloc((size_t)(f > 0 ? f : 1), sizeof(int));
	if (sx->a == NULL || cur == NULL) {
		free(cur);
		sx_clear(sx);
		return -1;
	}
	int pos = 0;
	sx_fill(sx, cur, 0, d, &pos);
	free(cur);
	return 0;
}

/**
 * @brief Values at the lattice points -> coefficients of the monomials of
 * the polynomial, in place.
 *
 * Point a of the lattice is p = c + sum_j a_j u_j, whose free coordinate j
 * is c_j + a_j step_j. The forward differences g[a] = Delta^a f(c) give
 * f = sum_a g[a] prod_j binom((p_j - c_j) / step_j, a_j), expanded axis by
 * axis.
 */
static void newton_to_monomials(isl_ctx *ctx, const simplex_t *sx, isl_val **g,
								isl_val *const *c, const long *step) {
	int f = sx->f, d = sx->d;
	int *b = calloc((size_t)(f > 0 ? f : 1), sizeof(int));

	/* forward differences, axis by axis */
	for (int j = 0; j < f; j++) {
		for (int k = 1; k <= d; k++) {
			for (int x = d; x >= k; x--) {
				for (int i = 0; i < sx->n; i++) {
					const int *a = SX_A(sx, i);
					if (a[j] != x) {
						continue;
					}
					memcpy(b, a, (size_t)f * sizeof(int));
					b[j]--;
					int ib = sx_rank(sx, b);
					g[i] = isl_val_sub(g[i], isl_val_copy(g[ib]));
				}
			}
		}
	}

	/* bc[k][e]: coefficient of p^e in binom((p - c) / step, k) */
	isl_val **bc = calloc((size_t)(d + 1) * (size_t)(d + 1), sizeof(isl_val *));
	isl_val **line_old = calloc((size_t)(d + 1), sizeof(isl_val *));
	int *ix = calloc((size_t)(d + 1), sizeof(int));
	for (int j = 0; j < f; j++) {
		for (size_t i = 0; i < (size_t)(d + 1) * (size_t)(d + 1); i++) {
			bc[i] = isl_val_zero(ctx);
		}
#define BC(k, e) bc[(size_t)(k) * (size_t)(d + 1) + (size_t)(e)]
		isl_val_free(BC(0, 0));
		BC(0, 0) = isl_val_one(ctx);
		for (int k = 1; k <= d; k++) {
			/* B_k = B_{k-1} * (p - c - (k-1) step) / (k step) */
			isl_val *shift =
				isl_val_sub(isl_val_neg(isl_val_copy(c[j])),
							isl_val_int_from_si(ctx, (long)(k - 1) * step[j]));
			isl_val *div = isl_val_int_from_si(ctx, (long)k * step[j]);
			for (int e = 0; e <= k; e++) {
				isl_val *v = isl_val_zero(ctx);
				if (e >= 1) {
					v = isl_val_add(v, isl_val_copy(BC(k - 1, e - 1)));
				}
				if (e <= k - 1) {
					v = isl_val_add(v, isl_val_mul(isl_val_copy(BC(k - 1, e)),
												   isl_val_copy(shift)));
				}
				isl_val_free(BC(k, e));
				BC(k, e) = isl_val_div(v, isl_val_copy(div));
			}
			isl_val_free(shift);
			isl_val_free(div);
		}

		/* along each line of axis j: new[e] = sum_{x >= e} old[x] B_x[e] */
		for (int i = 0; i < sx->n; i++) {
			const int *a = SX_A(sx, i);
			if (a[j] != 0) {
				continue;
			}
			int rest = 0;
			for (int k = 0; k < f; k++) {
				rest += a[k];
			}
			int len = d - rest;
			memcpy(b, a, (size_t)f * sizeof(int));
			for (int x = 0; x <= len; x++) {
				b[j] = x;
				ix[x] = sx_rank(sx, b);
				line_old[x] = isl_val_copy(g[ix[x]]);
			}
			for (int e = 0; e <= len; e++) {
				isl_val *v = isl_val_zero(ctx);
				for (int x = e; x <= len; x++) {
					v = isl_val_add(v, isl_val_mul(isl_val_copy(line_old[x]),
												   isl_val_copy(BC(x, e))));
				}
				isl_val_free(g[ix[e]]);
				g[ix[e]] = v;
			}
			for (int x = 0; x <= len; x++) {
				isl_val_free(line_old[x]);
			}
		}
		for (size_t i = 0; i < (size_t)(d + 1) * (size_t)(d + 1); i++) {
			isl_val_free(bc[i]);
		}
#undef BC
	}
	free(ix);
	free(line_old);
	free(bc);
	free(b);
}

/* sum_a coef[a] prod_j var[j]^{a_j} */
static __isl_give isl_qpolynomial *
monomials_to_qp(const simplex_t *sx, isl_val *const *coef,
				isl_qpolynomial *const *var, __isl_keep isl_space *params) {
	isl_qpolynomial *qp =
		isl_qpolynomial_zero_on_domain(isl_space_copy(params));
	for (int i = 0; i < sx->n; i++) {
		if (isl_val_is_zero(coef[i])) {
			continue;
		}
		isl_qpolynomial *t = isl_qpolynomial_val_on_domain(
			isl_space_copy(params), isl_val_copy(coef[i]));
		const int *a = SX_A(sx, i);
		for (int j = 0; j < sx->f; j++) {
			if (a[j] > 0) {
				t = isl_qpolynomial_mul(
					t, isl_qpolynomial_pow(isl_qpolynomial_copy(var[j]),
										   (unsigned)a[j]));
			}
		}
		qp = isl_qpolynomial_add(qp, t);
	}
	return qp;
}

/* ------------------------------------------------------------------------ */
/* Cells                                                                    */
/* ------------------------------------------------------------------------ */

typedef struct {
	isl_basic_set *dom; /* rational, params space */
	isl_multi_aff **vertex;
	int nvertex;
} cell_t;

typedef struct {
	cell_t *cell;
	int n;
	bool failed;
} cells_t;

static isl_stat collect_vertex(__isl_take isl_vertex *v, void *user) {
	cell_t *c = user;
	isl_multi_aff **grown =
		realloc(c->vertex, (size_t)(c->nvertex + 1) * sizeof(isl_multi_aff *));
	if (grown == NULL) {
		isl_vertex_free(v);
		return isl_stat_error;
	}
	c->vertex = grown;
	c->vertex[c->nvertex++] = isl_vertex_get_expr(v);
	isl_vertex_free(v);
	return isl_stat_ok;
}

static isl_stat collect_cell(__isl_take isl_cell *cell, void *user) {
	cells_t *cs = user;
	cell_t *grown = realloc(cs->cell, (size_t)(cs->n + 1) * sizeof(cell_t));
	if (grown == NULL) {
		isl_cell_free(cell);
		return isl_stat_error;
	}
	cs->cell = grown;
	cell_t *c = &cs->cell[cs->n++];
	memset(c, 0, sizeof(*c));
	c->dom = isl_cell_get_domain(cell);
	isl_stat stat = isl_cell_foreach_vertex(cell, collect_vertex, c);
	isl_cell_free(cell);
	return stat;
}

static void cells_clear(cells_t *cs) {
	for (int i = 0; i < cs->n; i++) {
		isl_basic_set_free(cs->cell[i].dom);
		for (int k = 0; k < cs->cell[i].nvertex; k++) {
			isl_multi_aff_free(cs->cell[i].vertex[k]);
		}
		free(cs->cell[i].vertex);
	}
	free(cs->cell);
}

/* dimension of the (lifted) polytope: its vars minus the rank of the var part
 * of its equalities */
static int polytope_dim(__isl_keep isl_basic_set *b) {
	isl_size n = isl_basic_set_dim(b, isl_dim_set);
	if (n < 0) {
		return -1;
	}
	isl_basic_set *hull = isl_basic_set_affine_hull(isl_basic_set_copy(b));
	isl_constraint_list *list = isl_basic_set_get_constraint_list(hull);
	isl_size nc = isl_constraint_list_n_constraint(list);
	int neq = 0;
	for (int i = 0; i < nc; i++) {
		isl_constraint *c = isl_constraint_list_get_at(list, i);
		neq += isl_constraint_is_equality(c) == isl_bool_true;
		isl_constraint_free(c);
	}
	qmat_t mat;
	int rank = 0;
	if (qmat_init(&mat, isl_basic_set_get_ctx(b), neq, n) == 0) {
		int r = 0;
		for (int i = 0; i < nc; i++) {
			isl_constraint *c = isl_constraint_list_get_at(list, i);
			if (isl_constraint_is_equality(c) == isl_bool_true) {
				for (int j = 0; j < n; j++) {
					isl_val_free(QM(&mat, r, j));
					QM(&mat, r, j) =
						isl_constraint_get_coefficient_val(c, isl_dim_set, j);
				}
				r++;
			}
			isl_constraint_free(c);
		}
		rank = qmat_rref(&mat, n, NULL);
		qmat_clear(&mat);
	}
	isl_constraint_list_free(list);
	isl_basic_set_free(hull);
	return n - rank;
}

/* the polynomial of one class of a cell */
typedef struct {
	isl_basic_set *bset; /* counted set (m params) */
	isl_basic_set *cb;	 /* integer cell, pset */
	isl_space *params;	 /* params space of bset */
	isl_space *pspace;	 /* pset space */
	int m, d, f;
	const int *free_dim; /* f free params */
	isl_val **const *u;	 /* u[j]: lattice step of free param j (m vals) */
	const long *step;	 /* free component of u[j] */
	const simplex_t *sx;
	long nsamples;
	int nscan; /* classes interpolated on all their points */
} fit_t;

static void vals_free(isl_val **v, int n) {
	for (int i = 0; i < n; i++) {
		isl_val_free(v[i]);
		v[i] = NULL;
	}
}

/* w = mult * sum_i z_i u_i: a step of the lattice, in params */
static void dir_step(const fit_t *ft, const int *z, long mult, isl_val **w) {
	isl_ctx *ctx = isl_basic_set_get_ctx(ft->cb);
	for (int k = 0; k < ft->m; k++) {
		w[k] = isl_val_zero(ctx);
		for (int i = 0; i < ft->f; i++) {
			if (z[i] != 0) {
				w[k] = isl_val_add(
					w[k], isl_val_mul(isl_val_copy(ft->u[i][k]),
									  isl_val_int_from_si(ctx, mult * z[i])));
			}
		}
	}
}

/* a, restricted to the anchors c with c + d * step(z) in the cell */
static __isl_give isl_set *
anchor_restrict(const fit_t *ft, __isl_take isl_set *a, const int *z) {
	isl_val **w = calloc((size_t)ft->m, sizeof(isl_val *));
	dir_step(ft, z, ft->d, w);
	a = isl_set_intersect(
		a, pset_translate(isl_set_from_basic_set(isl_basic_set_copy(ft->cb)), w,
						  ft->m));
	vals_free(w, ft->m);
	free(w);
	return a;
}

/* whether the columns 0..n-1 of z (f x f, column-major) are independent */
static bool dirs_independent(isl_ctx *ctx, const int *z, int f, int n) {
	qmat_t mat;
	if (qmat_init(&mat, ctx, n, f) != 0) {
		return false;
	}
	for (int r = 0; r < n; r++) {
		for (int k = 0; k < f; k++) {
			isl_val_free(QM(&mat, r, k));
			QM(&mat, r, k) = isl_val_int_from_si(ctx, z[r * f + k]);
		}
	}
	int rank = qmat_rref(&mat, f, NULL);
	qmat_clear(&mat);
	return rank == n;
}

/**
 * @brief Directions z (f x f, column j = direction j in units of the steps
 * u) and the set of anchors c such that the simplex c + d * step(z_j) is in
 * the cell. Axis directions first (both signs), then greedy, direction by
 * direction, among +-e_j +- e_k.
 * @return The anchors (non-empty), NULL if no directions were found.
 */
static __isl_give isl_set *find_directions(const fit_t *ft,
										   __isl_keep isl_set *cls, int *z) {
	isl_ctx *ctx = isl_set_get_ctx(cls);
	int f = ft->f;
	int *col = calloc((size_t)(f > 0 ? f : 1), sizeof(int));

	/* diagonal: all +, all -, per axis the sign that fits alone */
	for (int attempt = 0; attempt < 3; attempt++) {
		memset(z, 0, (size_t)f * (size_t)f * sizeof(int));
		for (int j = 0; j < f; j++) {
			int sign = attempt == 1 ? -1 : 1;
			if (attempt == 2) {
				memset(col, 0, (size_t)f * sizeof(int));
				col[j] = 1;
				isl_set *a = anchor_restrict(ft, isl_set_copy(cls), col);
				sign = isl_set_is_empty(a) == isl_bool_true ? -1 : 1;
				isl_set_free(a);
			}
			z[j * f + j] = sign;
		}
		isl_set *a = isl_set_copy(cls);
		for (int j = 0; j < f; j++) {
			a = anchor_restrict(ft, a, &z[j * f]);
		}
		if (isl_set_is_empty(a) == isl_bool_false) {
			free(col);
			return a;
		}
		isl_set_free(a);
	}

	/* greedy */
	isl_set *a = isl_set_copy(cls);
	memset(z, 0, (size_t)f * (size_t)f * sizeof(int));
	for (int j = 0; j < f && a != NULL; j++) {
		bool found = false;
		int ncand = 2 + 4 * (f - 1);
		for (int c = 0; c < ncand && !found; c++) {
			memset(col, 0, (size_t)f * sizeof(int));
			if (c < 2) {
				col[j] = c == 0 ? 1 : -1;
			} else {
				int i = (c - 2) / 4, kind = (c - 2) % 4;
				int k = i < j ? i : i + 1;
				col[j] = kind < 2 ? 1 : -1;
				col[k] = kind % 2 == 0 ? 1 : -1;
			}
			memcpy(&z[j * f], col, (size_t)f * sizeof(int));
			if (!dirs_independent(ctx, z, f, j + 1)) {
				continue;
			}
			isl_set *b = anchor_restrict(ft, isl_set_copy(a), col);
			if (isl_set_is_empty(b) == isl_bool_false) {
				isl_set_free(a);
				a = b;
				found = true;
			} else {
				isl_set_free(b);
			}
		}
		if (!found) {
			isl_set_free(a);
			a = NULL;
		}
	}
	free(col);
	return a;
}

/* lattice point c + sum_j a_j step(z_j) */
static void lattice_point(const fit_t *ft, isl_val *const *c, const int *a,
						  const int *z, isl_val **p) {
	isl_val **w = calloc((size_t)ft->m, sizeof(isl_val *));
	for (int k = 0; k < ft->m; k++) {
		p[k] = isl_val_copy(c[k]);
	}
	for (int j = 0; j < ft->f; j++) {
		if (a[j] == 0) {
			continue;
		}
		dir_step(ft, &z[j * ft->f], a[j], w);
		for (int k = 0; k < ft->m; k++) {
			p[k] = isl_val_add(p[k], w[k]);
			w[k] = NULL;
		}
	}
	free(w);
}

static bool dirs_diagonal(const int *z, int f) {
	for (int j = 0; j < f; j++) {
		for (int k = 0; k < f; k++) {
			if (j != k && z[j * f + k] != 0) {
				return false;
			}
		}
	}
	return true;
}

/**
 * @brief The lattice coordinates t as quasi-polynomials of the params:
 * p_free = c_free + q * (z t), i.e. t = z^-1 ((p_free - c_free) / q).
 */
static isl_qpolynomial **lattice_coordinates(const fit_t *ft, isl_val *const *c,
											 const int *z) {
	isl_ctx *ctx = isl_basic_set_get_ctx(ft->cb);
	int f = ft->f;
	qmat_t mat;
	if (qmat_init(&mat, ctx, f, 2 * f) != 0) {
		return NULL;
	}
	for (int r = 0; r < f; r++) {
		for (int k = 0; k < f; k++) {
			isl_val_free(QM(&mat, r, k));
			QM(&mat, r, k) = isl_val_int_from_si(ctx, z[k * f + r]);
		}
		isl_val_free(QM(&mat, r, f + r));
		QM(&mat, r, f + r) = isl_val_one(ctx);
	}
	qmat_rref(&mat, f, NULL);
	isl_qpolynomial **t = calloc((size_t)f, sizeof(isl_qpolynomial *));
	for (int j = 0; j < f; j++) {
		t[j] = isl_qpolynomial_zero_on_domain(isl_space_copy(ft->params));
		for (int k = 0; k < f; k++) {
			if (isl_val_is_zero(QM(&mat, j, f + k))) {
				continue;
			}
			int dim = ft->free_dim[k];
			isl_qpolynomial *y = isl_qpolynomial_add(
				isl_qpolynomial_var_on_domain(isl_space_copy(ft->params),
											  isl_dim_param, dim),
				isl_qpolynomial_val_on_domain(
					isl_space_copy(ft->params),
					isl_val_neg(isl_val_copy(c[dim]))));
			y = isl_qpolynomial_scale_val(
				y, isl_val_div(isl_val_copy(QM(&mat, j, f + k)),
							   isl_val_int_from_si(ctx, ft->step[k])));
			t[j] = isl_qpolynomial_add(t[j], y);
		}
	}
	qmat_clear(&mat);
	return t;
}

/* ------------------------------------------------------------------------ */
/* Bounded cells without a lattice: interpolation on all their points       */
/* ------------------------------------------------------------------------ */

/* rank tests modulo a prime: a point is kept when its monomials are
 * independent (mod P) of those of the points kept so far */
#define INTERP_PRIME ((uint64_t)0x1fffffffffffffffULL) /* 2^61 - 1 */
/* points of a bounded cell scanned at most */
#define INTERP_MAX_SCAN 20000

static uint64_t mod_mul(uint64_t a, uint64_t b) {
	__uint128_t r = (__uint128_t)a * b;
	uint64_t s = (uint64_t)(r & INTERP_PRIME) + (uint64_t)(r >> 61);
	s = (s & INTERP_PRIME) + (s >> 61);
	return s >= INTERP_PRIME ? s - INTERP_PRIME : s;
}

static uint64_t mod_pow(uint64_t a, uint64_t e) {
	uint64_t r = 1;
	while (e > 0) {
		if (e & 1) {
			r = mod_mul(r, a);
		}
		a = mod_mul(a, a);
		e >>= 1;
	}
	return r;
}

static uint64_t mod_from_long(long x) {
	long r = x % (long)INTERP_PRIME;
	return (uint64_t)(r < 0 ? r + (long)INTERP_PRIME : r);
}

typedef struct {
	const fit_t *ft;
	isl_val *const *c; /* center (m) */
	int nm;			   /* monomials */
	uint64_t *basis;   /* rank rows of nm, row r has pivot pivcol[r] = 1 */
	int *pivcol;
	int rank;
	isl_point **kept;
	long scanned;
	bool error;
} scan_t;

static isl_stat scan_point(__isl_take isl_point *pnt, void *user) {
	scan_t *sc = user;
	const fit_t *ft = sc->ft;
	if (++sc->scanned > INTERP_MAX_SCAN) {
		isl_point_free(pnt);
		sc->error = true;
		return isl_stat_error;
	}
	int f = ft->f, nm = sc->nm;
	uint64_t *y = calloc((size_t)(f > 0 ? f : 1), sizeof(uint64_t));
	for (int j = 0; j < f; j++) {
		isl_val *v =
			isl_point_get_coordinate_val(pnt, isl_dim_set, ft->free_dim[j]);
		v = isl_val_sub(v, isl_val_copy(sc->c[ft->free_dim[j]]));
		y[j] = mod_from_long(isl_val_get_num_si(v));
		isl_val_free(v);
	}
	uint64_t *row = &sc->basis[(size_t)sc->rank * (size_t)nm];
	for (int i = 0; i < nm; i++) {
		const int *a = SX_A(ft->sx, i);
		uint64_t v = 1;
		for (int j = 0; j < f; j++) {
			if (a[j] > 0) {
				v = mod_mul(v, mod_pow(y[j], (uint64_t)a[j]));
			}
		}
		row[i] = v;
	}
	free(y);
	for (int r = 0; r < sc->rank; r++) {
		uint64_t fac = row[sc->pivcol[r]];
		if (fac == 0) {
			continue;
		}
		const uint64_t *b = &sc->basis[(size_t)r * (size_t)nm];
		for (int i = 0; i < nm; i++) {
			uint64_t s = mod_mul(fac, b[i]);
			row[i] = row[i] >= s ? row[i] - s : row[i] + INTERP_PRIME - s;
		}
	}
	int piv = -1;
	for (int i = 0; i < nm && piv < 0; i++) {
		if (row[i] != 0) {
			piv = i;
		}
	}
	if (piv < 0) {
		isl_point_free(pnt);
		return isl_stat_ok;
	}
	uint64_t inv = mod_pow(row[piv], INTERP_PRIME - 2);
	for (int i = 0; i < nm; i++) {
		row[i] = mod_mul(row[i], inv);
	}
	/* keep the basis reduced: eliminate piv from the other rows */
	for (int r = 0; r < sc->rank; r++) {
		uint64_t *b = &sc->basis[(size_t)r * (size_t)nm];
		uint64_t fac = b[piv];
		if (fac == 0) {
			continue;
		}
		for (int i = 0; i < nm; i++) {
			uint64_t s = mod_mul(fac, row[i]);
			b[i] = b[i] >= s ? b[i] - s : b[i] + INTERP_PRIME - s;
		}
	}
	sc->pivcol[sc->rank] = piv;
	sc->kept[sc->rank] = pnt;
	sc->rank++;
	/* full rank: the polynomial is determined */
	return sc->rank == nm ? isl_stat_error : isl_stat_ok;
}

/**
 * @brief The polynomial of the class `cls` of a bounded cell, from points of
 * the class whose monomials span those of all its points: a polynomial of
 * degree <= d through them takes the right value at every point of the class.
 * @return The polynomial, NULL on error (or a class too large to scan).
 */
static __isl_give isl_qpolynomial *fit_class_points(fit_t *ft,
													__isl_keep isl_set *cls) {
	isl_ctx *ctx = isl_set_get_ctx(cls);
	int m = ft->m, f = ft->f, nm = ft->sx->n;
	isl_point *cp = small_point(isl_set_copy(cls));
	isl_val **c = calloc((size_t)m, sizeof(isl_val *));
	for (int k = 0; k < m; k++) {
		c[k] = isl_point_get_coordinate_val(cp, isl_dim_set, k);
	}
	isl_point_free(cp);

	scan_t sc = {.ft = ft,
				 .c = c,
				 .nm = nm,
				 .basis = calloc((size_t)nm * (size_t)nm, sizeof(uint64_t)),
				 .pivcol = calloc((size_t)nm, sizeof(int)),
				 .rank = 0,
				 .kept = calloc((size_t)nm, sizeof(isl_point *)),
				 .scanned = 0,
				 .error = false};
	isl_set_foreach_point(cls, scan_point, &sc);
	free(sc.basis);

	isl_qpolynomial *qp = NULL;
	qmat_t sys = {0};
	if (!sc.error && qmat_init(&sys, ctx, sc.rank, nm + 1) == 0) {
		bool ok = true;
		isl_val **p = calloc((size_t)m, sizeof(isl_val *));
		for (int r = 0; r < sc.rank && ok; r++) {
			for (int k = 0; k < m; k++) {
				p[k] = isl_point_get_coordinate_val(sc.kept[r], isl_dim_set, k);
			}
			for (int i = 0; i < nm; i++) {
				const int *a = SX_A(ft->sx, i);
				isl_val *v = isl_val_one(ctx);
				for (int j = 0; j < f; j++) {
					if (a[j] > 0) {
						isl_val *y =
							isl_val_sub(isl_val_copy(p[ft->free_dim[j]]),
										isl_val_copy(c[ft->free_dim[j]]));
						isl_val *pw = isl_val_one(ctx);
						for (int e = 0; e < a[j]; e++) {
							pw = isl_val_mul(pw, isl_val_copy(y));
						}
						isl_val_free(y);
						v = isl_val_mul(v, pw);
					}
				}
				isl_val_free(QM(&sys, r, i));
				QM(&sys, r, i) = v;
			}
			isl_val *count = count_at(ft->bset, p, m);
			ft->nsamples++;
			ok = count != NULL;
			isl_val_free(QM(&sys, r, nm));
			QM(&sys, r, nm) = ok ? count : isl_val_zero(ctx);
			vals_free(p, m);
		}
		free(p);
		if (ok) {
			int *pivot =
				calloc((size_t)(sc.rank > 0 ? sc.rank : 1), sizeof(int));
			int rank = qmat_rref(&sys, nm, pivot);
			isl_val **coef = calloc((size_t)nm, sizeof(isl_val *));
			for (int i = 0; i < nm; i++) {
				coef[i] = isl_val_zero(ctx);
			}
			for (int r = 0; r < rank; r++) {
				isl_val_free(coef[pivot[r]]);
				coef[pivot[r]] = isl_val_copy(QM(&sys, r, nm));
			}
			isl_qpolynomial **var =
				calloc((size_t)(f > 0 ? f : 1), sizeof(isl_qpolynomial *));
			for (int j = 0; j < f; j++) {
				var[j] = isl_qpolynomial_add(
					isl_qpolynomial_var_on_domain(isl_space_copy(ft->params),
												  isl_dim_param,
												  ft->free_dim[j]),
					isl_qpolynomial_val_on_domain(
						isl_space_copy(ft->params),
						isl_val_neg(isl_val_copy(c[ft->free_dim[j]]))));
			}
			qp = monomials_to_qp(ft->sx, coef, var, ft->params);
			for (int j = 0; j < f; j++) {
				isl_qpolynomial_free(var[j]);
			}
			free(var);
			vals_free(coef, nm);
			free(coef);
			free(pivot);
		}
		qmat_clear(&sys);
	}
	for (int r = 0; r < sc.rank; r++) {
		isl_point_free(sc.kept[r]);
	}
	free(sc.kept);
	free(sc.pivcol);
	vals_free(c, m);
	free(c);
	return qp;
}
/**
 * @brief The polynomial of the class `cls` of the cell.
 * @param empty Set when the class has no point in the cell (result NULL).
 * @return The polynomial, NULL if none could be fitted (or empty).
 */
static __isl_give isl_qpolynomial *fit_class(fit_t *ft, __isl_take isl_set *cls,
											 bool *empty) {
	isl_ctx *ctx = isl_set_get_ctx(cls);
	int m = ft->m, f = ft->f;
	*empty = false;
	isl_bool e = isl_set_is_empty(cls);
	if (e != isl_bool_false) {
		*empty = e == isl_bool_true;
		isl_set_free(cls);
		return NULL;
	}

	int *z = calloc((size_t)(f > 0 ? f * f : 1), sizeof(int));
	isl_set *anchor = find_directions(ft, cls, z);
	if (anchor == NULL) {
		free(z);
		isl_qpolynomial *qp = NULL;
		isl_bool bounded = isl_basic_set_is_bounded(ft->cb);
		if (bounded == isl_bool_true) {
			qp = fit_class_points(ft, cls);
			ft->nscan++;
		}
		if (interp_debug() && qp == NULL) {
			fprintf(
				stderr,
				"interp: no lattice in a class (bounded cell: %d): ", bounded);
			isl_basic_set_dump(ft->cb);
		}
		isl_set_free(cls);
		return qp;
	}
	isl_set_free(cls);

	isl_point *cp = small_point(anchor);
	isl_val **c = calloc((size_t)m, sizeof(isl_val *));
	isl_val **p = calloc((size_t)m, sizeof(isl_val *));
	isl_val **g = calloc((size_t)ft->sx->n, sizeof(isl_val *));
	for (int k = 0; k < m; k++) {
		c[k] = isl_point_get_coordinate_val(cp, isl_dim_set, k);
	}
	isl_point_free(cp);

	bool ok = true;
	for (int i = 0; i < ft->sx->n && ok; i++) {
		lattice_point(ft, c, SX_A(ft->sx, i), z, p);
		g[i] = count_at(ft->bset, p, m);
		ok = g[i] != NULL;
		vals_free(p, m);
	}
	ft->nsamples += ft->sx->n;

	isl_qpolynomial *qp = NULL;
	if (ok) {
		isl_val **cf = calloc((size_t)(f > 0 ? f : 1), sizeof(isl_val *));
		long *st = calloc((size_t)(f > 0 ? f : 1), sizeof(long));
		isl_qpolynomial **var =
			calloc((size_t)(f > 0 ? f : 1), sizeof(isl_qpolynomial *));
		if (dirs_diagonal(z, f)) {
			/* monomials of the params directly */
			for (int j = 0; j < f; j++) {
				cf[j] = isl_val_copy(c[ft->free_dim[j]]);
				st[j] = ft->step[j] * z[j * f + j];
				var[j] = isl_qpolynomial_var_on_domain(
					isl_space_copy(ft->params), isl_dim_param, ft->free_dim[j]);
			}
		} else {
			/* monomials of the lattice coordinates t */
			isl_qpolynomial **t = lattice_coordinates(ft, c, z);
			for (int j = 0; j < f; j++) {
				cf[j] = isl_val_zero(ctx);
				st[j] = 1;
				var[j] = t != NULL ? t[j] : NULL;
			}
			free(t);
		}
		newton_to_monomials(ctx, ft->sx, g, cf, st);
		qp = monomials_to_qp(ft->sx, g, var, ft->params);
		vals_free(cf, f);
		for (int j = 0; j < f; j++) {
			isl_qpolynomial_free(var[j]);
		}
		free(var);
		free(cf);
		free(st);
	}

	/* guard: a few points beyond the lattice */
	int checked = 0;
	int *a = calloc((size_t)(f > 0 ? f : 1), sizeof(int));
	for (int j = 0; j < f && qp != NULL && checked < 2; j++) {
		memset(a, 0, (size_t)f * sizeof(int));
		a[j] = ft->d + 1;
		lattice_point(ft, c, a, z, p);
		isl_basic_set *pt =
			isl_basic_set_from_point(pset_point(ft->pspace, p, m));
		isl_bool in = isl_basic_set_is_subset(pt, ft->cb);
		isl_basic_set_free(pt);
		if (in == isl_bool_true) {
			isl_val *want = count_at(ft->bset, p, m);
			isl_val *got = isl_qpolynomial_eval(isl_qpolynomial_copy(qp),
												params_point(ft->params, p, m));
			ft->nsamples++;
			if (want == NULL || got == NULL || !isl_val_eq(want, got)) {
				interp_error("interpolated count does not match an instance");
				isl_qpolynomial_free(qp);
				qp = NULL;
			}
			isl_val_free(want);
			isl_val_free(got);
			checked++;
		}
		vals_free(p, m);
	}
	free(a);

	for (int i = 0; i < ft->sx->n; i++) {
		isl_val_free(g[i]);
	}
	vals_free(c, m);
	free(g);
	free(p);
	free(c);
	free(z);
	return qp;
}
/**
 * @brief The quasi-polynomial of a cell (valid on its closure).
 * @return NULL if it could not be fitted.
 */
static __isl_give isl_qpolynomial *
fit_cell(__isl_keep isl_basic_set *bset, __isl_keep isl_basic_set *cb,
		 const cell_t *cell, int d, __isl_keep isl_space *params,
		 __isl_keep isl_space *pspace, long *nsamples) {
	isl_ctx *ctx = isl_basic_set_get_ctx(bset);
	isl_size m = isl_space_dim(params, isl_dim_param);
	isl_qpolynomial *res = NULL;

	/* equalities of the cell: dependent params follow the free ones */
	isl_basic_set *hull = isl_basic_set_affine_hull(isl_basic_set_copy(cb));
	isl_constraint_list *list = isl_basic_set_get_constraint_list(hull);
	isl_size nc = isl_constraint_list_n_constraint(list);
	int neq = 0;
	for (int i = 0; i < nc; i++) {
		isl_constraint *c = isl_constraint_list_get_at(list, i);
		neq += isl_constraint_is_equality(c) == isl_bool_true;
		isl_constraint_free(c);
	}
	qmat_t eq;
	qmat_init(&eq, ctx, neq, m + 1);
	for (int i = 0, r = 0; i < nc; i++) {
		isl_constraint *c = isl_constraint_list_get_at(list, i);
		if (isl_constraint_is_equality(c) == isl_bool_true) {
			for (int j = 0; j < m; j++) {
				isl_val_free(QM(&eq, r, j));
				QM(&eq, r, j) =
					isl_constraint_get_coefficient_val(c, isl_dim_set, j);
			}
			isl_val_free(QM(&eq, r, m));
			QM(&eq, r, m) = isl_constraint_get_constant_val(c);
			r++;
		}
		isl_constraint_free(c);
	}
	isl_constraint_list_free(list);
	isl_basic_set_free(hull);
	int *pivot = calloc((size_t)(neq > 0 ? neq : 1), sizeof(int));
	int rank = qmat_rref(&eq, m, pivot);
	int *dep_row = calloc((size_t)m, sizeof(int));
	for (int j = 0; j < m; j++) {
		dep_row[j] = -1;
	}
	for (int r = 0; r < rank; r++) {
		dep_row[pivot[r]] = r;
	}
	int f = m - rank;
	int *free_dim = calloc((size_t)(f > 0 ? f : 1), sizeof(int));
	for (int j = 0, k = 0; j < m; j++) {
		if (dep_row[j] < 0) {
			free_dim[k++] = j;
		}
	}

	/* w[j][k]: change of param k for a unit change of free param j;
	 * period q[j]; lattice step u[j] = q[j] w[j] */
	isl_val ***u = calloc((size_t)(f > 0 ? f : 1), sizeof(isl_val **));
	long *q = calloc((size_t)(f > 0 ? f : 1), sizeof(long));
	bool ok = true;
	/* rows[r * f + j]: coefficient of free param j in vertex coordinate r */
	int nrow = 0;
	for (int v = 0; v < cell->nvertex; v++) {
		nrow += isl_multi_aff_dim(cell->vertex[v], isl_dim_out);
	}
	isl_val **rows =
		calloc((size_t)(nrow > 0 ? nrow : 1) * (size_t)(f > 0 ? f : 1),
			   sizeof(isl_val *));
	for (int j = 0; j < f && ok; j++) {
		isl_val **w = calloc((size_t)m, sizeof(isl_val *));
		for (int k = 0; k < m; k++) {
			if (k == free_dim[j]) {
				w[k] = isl_val_one(ctx);
			} else if (dep_row[k] >= 0) {
				w[k] =
					isl_val_neg(isl_val_copy(QM(&eq, dep_row[k], free_dim[j])));
			} else {
				w[k] = isl_val_zero(ctx);
			}
		}
		long per = 1;
		for (int k = 0; k < m && per > 0; k++) {
			per = lcm_long(per, val_den(w[k]));
		}
		for (int v = 0, row = 0; v < cell->nvertex && per > 0; v++) {
			isl_size nx = isl_multi_aff_dim(cell->vertex[v], isl_dim_out);
			for (int x = 0; x < nx && per > 0; x++, row++) {
				isl_aff *aff = isl_multi_aff_get_at(cell->vertex[v], x);
				isl_val *s = isl_val_zero(ctx);
				for (int k = 0; k < m; k++) {
					s = isl_val_add(s, isl_val_mul(isl_aff_get_coefficient_val(
													   aff, isl_dim_param, k),
												   isl_val_copy(w[k])));
				}
				per = lcm_long(per, val_den(s));
				rows[(size_t)row * (size_t)f + (size_t)j] = s;
				isl_aff_free(aff);
			}
		}
		if (per <= 0 || per > INTERP_MAX_PERIOD) {
			interp_error("period too large");
			ok = false;
		}
		q[j] = per;
		u[j] = w;
		for (int k = 0; k < m; k++) {
			w[k] = isl_val_mul(w[k], isl_val_int_from_si(ctx, per));
		}
	}

	/* classes: the values of the fractional parts of the vertices, i.e. of
	 * (R_r . p_free) mod D_r over the rows r with a denominator D_r > 1; the
	 * group they generate from the unit vectors of the free params */
	long *rmod = calloc((size_t)(nrow > 0 ? nrow : 1), sizeof(long));
	long *rcoef = calloc(
		(size_t)(nrow > 0 ? nrow : 1) * (size_t)(f > 0 ? f : 1), sizeof(long));
	int nr = 0;
	for (int r = 0; r < nrow && ok; r++) {
		long den = 1;
		for (int j = 0; j < f; j++) {
			den =
				lcm_long(den, val_den(rows[(size_t)r * (size_t)f + (size_t)j]));
		}
		if (den <= 1) {
			continue;
		}
		long *rc = &rcoef[(size_t)nr * (size_t)f];
		for (int j = 0; j < f; j++) {
			isl_val *v = isl_val_mul(
				isl_val_copy(rows[(size_t)r * (size_t)f + (size_t)j]),
				isl_val_int_from_si(ctx, den));
			long c = isl_val_get_num_si(v) % den;
			rc[j] = c < 0 ? c + den : c;
			isl_val_free(v);
		}
		bool dup = false;
		for (int o = 0; o < nr && !dup; o++) {
			dup = rmod[o] == den && memcmp(&rcoef[(size_t)o * (size_t)f], rc,
										   (size_t)f * sizeof(long)) == 0;
		}
		if (!dup) {
			rmod[nr++] = den;
		}
	}
	long *group = calloc((size_t)INTERP_MAX_CLASSES * (size_t)(nr > 0 ? nr : 1),
						 sizeof(long));
	long nclass = 1;
	for (long gi = 0; gi < nclass && ok; gi++) {
		for (int j = 0; j < f && ok; j++) {
			long h[nr > 0 ? nr : 1];
			for (int r = 0; r < nr; r++) {
				h[r] = (group[gi * nr + r] +
						rcoef[(size_t)r * (size_t)f + (size_t)j]) %
					   rmod[r];
			}
			bool seen = false;
			for (long o = 0; o < nclass && !seen; o++) {
				seen =
					memcmp(&group[o * nr], h, (size_t)nr * sizeof(long)) == 0;
			}
			if (!seen) {
				if (nclass >= INTERP_MAX_CLASSES) {
					interp_error("too many residue classes");
					ok = false;
					break;
				}
				memcpy(&group[nclass * nr], h, (size_t)nr * sizeof(long));
				nclass++;
			}
		}
	}
	/* rows enough to tell the classes apart */
	int *sel = calloc((size_t)(nr > 0 ? nr : 1), sizeof(int));
	int nsel = 0;
	long distinct = 1;
	for (int r = 0; r < nr && ok && distinct < nclass; r++) {
		sel[nsel] = r;
		long cnt = 0;
		for (long a = 0; a < nclass; a++) {
			bool first = true;
			for (long b = 0; b < a && first; b++) {
				bool same = true;
				for (int k = 0; k <= nsel && same; k++) {
					same = group[a * nr + sel[k]] == group[b * nr + sel[k]];
				}
				first = !same;
			}
			cnt += first;
		}
		if (cnt > distinct) {
			distinct = cnt;
			nsel++;
		}
	}

	simplex_t sx = {0};
	if (ok && sx_init(&sx, f, d) != 0) {
		interp_error("too many interpolation points");
		ok = false;
	}

	fit_t ft = {.bset = bset,
				.cb = cb,
				.params = params,
				.pspace = pspace,
				.m = m,
				.d = d,
				.f = f,
				.free_dim = free_dim,
				.u = (isl_val * *const *)u,
				.step = q,
				.sx = &sx,
				.nsamples = 0,
				.nscan = 0};

	long nalloc = ok ? nclass : 1;
	isl_qpolynomial **cls_qp =
		calloc((size_t)nalloc, sizeof(isl_qpolynomial *));
	for (long ci = 0; ok && ci < nclass; ci++) {
		isl_set *cls = isl_set_from_basic_set(isl_basic_set_copy(cb));
		for (int k = 0; k < nsel; k++) {
			int r = sel[k];
			isl_aff *aff = isl_aff_zero_on_domain(
				isl_local_space_from_space(isl_space_copy(pspace)));
			for (int j = 0; j < f; j++) {
				aff = isl_aff_set_coefficient_si(
					aff, isl_dim_in, free_dim[j],
					(int)rcoef[(size_t)r * (size_t)f + (size_t)j]);
			}
			aff = isl_aff_mod_val(aff, isl_val_int_from_si(ctx, rmod[r]));
			aff = isl_aff_add_constant_si(aff, (int)-group[ci * nr + r]);
			cls = isl_set_intersect(
				cls, isl_set_from_basic_set(isl_aff_zero_basic_set(aff)));
		}
		bool empty = false;
		cls_qp[ci] = fit_class(&ft, cls, &empty);
		if (cls_qp[ci] == NULL) {
			if (empty) {
				cls_qp[ci] =
					isl_qpolynomial_zero_on_domain(isl_space_copy(params));
			} else {
				ok = false;
			}
		}
	}
	*nsamples += ft.nsamples;
	if (interp_debug() && (ft.nscan > 0 || nclass > 1)) {
		fprintf(stderr,
				"interp: %ld classes (%d rows), %d interpolated on all their "
				"points\n",
				nclass, nsel, ft.nscan);
	}

	if (ok) {
		bool same = true;
		for (long ci = 1; ci < nclass && same; ci++) {
			same = isl_qpolynomial_plain_is_equal(cls_qp[0], cls_qp[ci]) ==
				   isl_bool_true;
		}
		if (same) {
			res = isl_qpolynomial_copy(cls_qp[0]);
		} else {
			/* sum_g prod_r L_{g_r}((R_r . p) mod D_r) P_g */
			res = isl_qpolynomial_zero_on_domain(isl_space_copy(params));
			for (long ci = 0; ci < nclass; ci++) {
				isl_qpolynomial *t = isl_qpolynomial_copy(cls_qp[ci]);
				for (int k = 0; k < nsel; k++) {
					int r = sel[k];
					long g = group[ci * nr + r];
					isl_aff *aff = isl_aff_zero_on_domain(
						isl_local_space_from_space(isl_space_copy(params)));
					for (int j = 0; j < f; j++) {
						aff = isl_aff_set_coefficient_si(
							aff, isl_dim_param, free_dim[j],
							(int)rcoef[(size_t)r * (size_t)f + (size_t)j]);
					}
					aff =
						isl_aff_mod_val(aff, isl_val_int_from_si(ctx, rmod[r]));
					isl_qpolynomial *mod = isl_qpolynomial_from_aff(aff);
					for (long sv = 0; sv < rmod[r]; sv++) {
						if (sv == g) {
							continue;
						}
						isl_qpolynomial *fac = isl_qpolynomial_add(
							isl_qpolynomial_copy(mod),
							isl_qpolynomial_val_on_domain(
								isl_space_copy(params),
								isl_val_int_from_si(ctx, -sv)));
						fac = isl_qpolynomial_scale_val(
							fac, isl_val_div(isl_val_one(ctx),
											 isl_val_int_from_si(ctx, g - sv)));
						t = isl_qpolynomial_mul(t, fac);
					}
					isl_qpolynomial_free(mod);
				}
				res = isl_qpolynomial_add(res, t);
			}
		}
	}

	free(sel);
	free(group);
	free(rmod);
	free(rcoef);
	for (int i = 0; i < nrow * f; i++) {
		isl_val_free(rows[i]);
	}
	free(rows);
	for (long ci = 0; ci < nalloc; ci++) {
		isl_qpolynomial_free(cls_qp[ci]);
	}
	free(cls_qp);
	if (sx.a != NULL) {
		sx_clear(&sx);
	}
	for (int j = 0; j < f; j++) {
		if (u[j] != NULL) {
			vals_free(u[j], m);
			free(u[j]);
		}
	}
	free(u);
	free(q);
	free(free_dim);
	free(dep_row);
	free(pivot);
	qmat_clear(&eq);
	return res;
}

/* ------------------------------------------------------------------------ */
/* Cells without a lattice: one piece per point                             */
/* ------------------------------------------------------------------------ */

typedef struct {
	isl_basic_set *bset;
	isl_space *params;
	int m;
	isl_pw_qpolynomial *res;
} points_t;

static isl_stat point_piece(__isl_take isl_point *pnt, void *user) {
	points_t *pt = user;
	isl_val **p = calloc((size_t)(pt->m > 0 ? pt->m : 1), sizeof(isl_val *));
	for (int k = 0; k < pt->m; k++) {
		p[k] = isl_point_get_coordinate_val(pnt, isl_dim_set, k);
	}
	isl_val *v = count_at(pt->bset, p, pt->m);
	isl_set *dom = pset_to_params(isl_set_from_point(pnt), pt->params);
	vals_free(p, pt->m);
	free(p);
	if (v == NULL || dom == NULL) {
		isl_val_free(v);
		isl_set_free(dom);
		return isl_stat_error;
	}
	pt->res = isl_pw_qpolynomial_add(
		pt->res,
		isl_pw_qpolynomial_alloc(
			dom, isl_qpolynomial_val_on_domain(isl_space_copy(pt->params), v)));
	return pt->res != NULL ? isl_stat_ok : isl_stat_error;
}

static __isl_give isl_pw_qpolynomial *pw_zero(__isl_keep isl_space *params) {
	return isl_pw_qpolynomial_alloc(
		isl_set_empty(isl_space_copy(params)),
		isl_qpolynomial_zero_on_domain(isl_space_copy(params)));
}

static __isl_give isl_pw_qpolynomial *
point_pieces(__isl_keep isl_basic_set *bset, __isl_keep isl_set *piece,
			 __isl_keep isl_space *params, int m) {
	isl_bool bounded = isl_set_is_bounded(piece);
	if (bounded != isl_bool_true) {
		interp_error("no interpolation lattice fits in an unbounded chamber");
		return NULL;
	}
	isl_val *n = isl_set_count_val(piece);
	bool small = n != NULL && isl_val_cmp_si(n, INTERP_POINT_PIECES_LIMIT) <= 0;
	isl_val_free(n);
	if (!small) {
		interp_error("no interpolation lattice fits in a large chamber");
		return NULL;
	}
	points_t pt = {
		.bset = bset, .params = params, .m = m, .res = pw_zero(params)};
	if (isl_set_foreach_point(piece, point_piece, &pt) < 0) {
		isl_pw_qpolynomial_free(pt.res);
		return NULL;
	}
	return pt.res;
}

/* ------------------------------------------------------------------------ */
/* Thin cells: slices                                                       */
/* ------------------------------------------------------------------------ */

/* slices of a thin cell at most */
#define INTERP_MAX_SLICES 64

/**
 * @brief The inequality of the cell with the fewest integer values of its
 * linear part on the cell (at least 2), and their range.
 * @return The linear part as an aff, NULL if none has at most
 * INTERP_MAX_SLICES values.
 */
static __isl_give isl_aff *thinnest_direction(__isl_keep isl_basic_set *cb,
											  long *lo, long *hi) {
	isl_set *cell = isl_set_from_basic_set(isl_basic_set_copy(cb));
	isl_constraint_list *list = isl_basic_set_get_constraint_list(cb);
	isl_size n = isl_constraint_list_n_constraint(list);
	isl_aff *best = NULL;
	long best_width = INTERP_MAX_SLICES + 1;
	for (int i = 0; i < n; i++) {
		isl_constraint *c = isl_constraint_list_get_at(list, i);
		if (isl_constraint_is_equality(c) == isl_bool_true) {
			isl_constraint_free(c);
			continue;
		}
		isl_aff *aff = isl_constraint_get_aff(c);
		isl_constraint_free(c);
		aff = isl_aff_set_constant_si(aff, 0);
		isl_val *mn = isl_set_min_val(cell, aff);
		isl_val *mx = isl_set_max_val(cell, aff);
		bool ok = mn != NULL && mx != NULL && isl_val_is_int(mn) &&
				  isl_val_is_int(mx);
		long width = ok ? isl_val_get_num_si(mx) - isl_val_get_num_si(mn) + 1
						: best_width;
		if (ok && width >= 2 && width < best_width) {
			best_width = width;
			*lo = isl_val_get_num_si(mn);
			*hi = isl_val_get_num_si(mx);
			isl_aff_free(best);
			best = aff;
			aff = NULL;
		}
		isl_aff_free(aff);
		isl_val_free(mn);
		isl_val_free(mx);
	}
	isl_constraint_list_free(list);
	isl_set_free(cell);
	return best;
}

/**
 * @brief The count on `piece` (a part of the closed cell `cb`): the
 * interpolated quasi-polynomial of the cell, or else, for a thin cell, the
 * counts on its slices along its thinnest direction, or else one piece per
 * point.
 */
static __isl_give isl_pw_qpolynomial *
fit_region(__isl_keep isl_basic_set *bset, __isl_keep isl_basic_set *cb,
		   __isl_keep isl_set *piece, const cell_t *cell, int d,
		   __isl_keep isl_space *params, __isl_keep isl_space *pspace,
		   long *nsamples, int *nslices, int depth) {
	isl_size m = isl_space_dim(params, isl_dim_param);
	isl_qpolynomial *qp = fit_cell(bset, cb, cell, d, params, pspace, nsamples);
	if (qp != NULL) {
		return isl_pw_qpolynomial_alloc(
			pset_to_params(isl_set_copy(piece), params), qp);
	}

	long lo = 0, hi = -1;
	isl_aff *dir = depth < m ? thinnest_direction(cb, &lo, &hi) : NULL;
	if (dir == NULL) {
		return point_pieces(bset, piece, params, m);
	}
	isl_pw_qpolynomial *res = pw_zero(params);
	for (long v = lo; v <= hi && res != NULL; v++) {
		isl_aff *eq = isl_aff_add_constant_si(isl_aff_copy(dir), (int)-v);
		isl_basic_set *slice = isl_aff_zero_basic_set(eq);
		isl_basic_set *cbs = isl_basic_set_intersect(isl_basic_set_copy(cb),
													 isl_basic_set_copy(slice));
		isl_set *ps = isl_set_intersect(isl_set_copy(piece),
										isl_set_from_basic_set(slice));
		isl_bool empty = isl_set_is_empty(ps);
		if (empty == isl_bool_false) {
			(*nslices)++;
			isl_pw_qpolynomial *pw =
				fit_region(bset, cbs, ps, cell, d, params, pspace, nsamples,
						   nslices, depth + 1);
			res = pw == NULL ? isl_pw_qpolynomial_free(res)
							 : isl_pw_qpolynomial_add(res, pw);
		} else if (empty < 0) {
			res = isl_pw_qpolynomial_free(res);
		}
		isl_set_free(ps);
		isl_basic_set_free(cbs);
	}
	isl_aff_free(dir);
	return res;
}

/* ------------------------------------------------------------------------ */
/* Basic sets and sets                                                      */
/* ------------------------------------------------------------------------ */

static __isl_give isl_pw_qpolynomial *card_bset(__isl_keep isl_basic_set *bset,
												__isl_keep isl_space *params) {
	isl_size m = isl_space_dim(params, isl_dim_param);
	isl_size n = isl_basic_set_dim(bset, isl_dim_set);
	if (m < 0 || n < 0) {
		return NULL;
	}
	if (n == 0) {
		isl_set *dom =
			isl_set_params(isl_set_from_basic_set(isl_basic_set_copy(bset)));
		return isl_pw_qpolynomial_alloc(
			dom, isl_qpolynomial_one_on_domain(isl_space_copy(params)));
	}

	isl_basic_set *lifted =
		isl_basic_set_flatten(isl_basic_set_lift(isl_basic_set_copy(bset)));
	int d = polytope_dim(lifted);
	isl_vertices *vertices = isl_basic_set_compute_vertices(lifted);
	isl_basic_set_free(lifted);
	if (vertices == NULL || d < 0) {
		isl_vertices_free(vertices);
		interp_error("failed to compute the vertices");
		return NULL;
	}
	cells_t cs = {0};
	isl_stat stat = isl_vertices_foreach_cell(vertices, collect_cell, &cs);
	isl_vertices_free(vertices);
	if (stat < 0) {
		cells_clear(&cs);
		return NULL;
	}

	isl_space *pspace = pset_space(params);
	isl_set *done = isl_set_empty(isl_space_copy(pspace));
	isl_pw_qpolynomial *res = pw_zero(params);
	long nsamples = 0;
	int nslices = 0;
	for (int i = 0; i < cs.n && res != NULL; i++) {
		isl_basic_set *cb = transfer_constraints(cs.cell[i].dom, isl_dim_param,
												 pspace, isl_dim_set);
		if (cb == NULL) {
			isl_pw_qpolynomial_free(res);
			res = NULL;
			break;
		}
		isl_set *piece = isl_set_subtract(
			isl_set_from_basic_set(isl_basic_set_copy(cb)), isl_set_copy(done));
		done = isl_set_coalesce(isl_set_union(
			done, isl_set_from_basic_set(isl_basic_set_copy(cb))));
		isl_bool empty = isl_set_is_empty(piece);
		if (empty != isl_bool_false) {
			isl_set_free(piece);
			isl_basic_set_free(cb);
			if (empty < 0) {
				isl_pw_qpolynomial_free(res);
				res = NULL;
			}
			continue;
		}

		isl_pw_qpolynomial *pw =
			fit_region(bset, cb, piece, &cs.cell[i], d, params, pspace,
					   &nsamples, &nslices, 0);
		isl_set_free(piece);
		isl_basic_set_free(cb);
		if (pw == NULL) {
			isl_pw_qpolynomial_free(res);
			res = NULL;
			break;
		}
		res = isl_pw_qpolynomial_add(res, pw);
	}
	if (interp_debug()) {
		fprintf(stderr,
				"interp: %d params, %d vars (dim %d), %d cells (%d slices), "
				"%ld counted instances\n",
				m, n, d, cs.n, nslices, nsamples);
	}
	isl_set_free(done);
	isl_space_free(pspace);
	cells_clear(&cs);
	return res;
}

__isl_give isl_pw_qpolynomial *
trahrhe_set_card_interp(__isl_take isl_set *set) {
	if (set == NULL) {
		return NULL;
	}
	isl_space *params = isl_space_params(isl_set_get_space(set));
	isl_size m = isl_space_dim(params, isl_dim_param);
	if (m < 0) {
		isl_space_free(params);
		isl_set_free(set);
		return NULL;
	}
	if (m == 0) {
		isl_val *v = count_fixed(set);
		if (v == NULL) {
			isl_space_free(params);
			return NULL;
		}
		return isl_pw_qpolynomial_alloc(
			isl_set_universe(isl_space_copy(params)),
			isl_qpolynomial_val_on_domain(params, v));
	}

	set = isl_set_make_disjoint(set);
	isl_basic_set_list *list = isl_set_get_basic_set_list(set);
	isl_set_free(set);
	isl_size n = isl_basic_set_list_n_basic_set(list);
	isl_pw_qpolynomial *res = n < 0 ? NULL : pw_zero(params);
	for (int i = 0; i < n && res != NULL; i++) {
		isl_basic_set *b = isl_basic_set_list_get_at(list, i);
		isl_pw_qpolynomial *pw = card_bset(b, params);
		isl_basic_set_free(b);
		if (pw == NULL) {
			isl_pw_qpolynomial_free(res);
			res = NULL;
			break;
		}
		res = isl_pw_qpolynomial_add(res, pw);
	}
	isl_basic_set_list_free(list);
	isl_space_free(params);
	return isl_pw_qpolynomial_coalesce(res);
}
