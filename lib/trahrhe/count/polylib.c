/**
 * @file
 * The PolyLib counter (see count.h): PolyLib's Polyhedron_Enumerate, the
 * Clauss-Loechner parametric Ehrhart polynomials, on each lifted disjoint
 * basic set, converted to an isl piecewise quasi-polynomial.
 *
 * PolyLib (MIT) gives a list of validity domains, each with an evalue: a
 * tree of polynomial nodes (sum_i arr[i] p^i) and periodic nodes (arr[p mod
 * size]) in one param each. Periodic nodes become Lagrange indicators of the
 * residue (see internal.h).
 */
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>

#include <gmp.h>

#include <isl/aff.h>
#include <isl/constraint.h>
#include <isl/local_space.h>
#include <isl/map.h>
#include <isl/polynomial.h>
#include <isl/set.h>
#include <isl/space.h>
#include <isl/val.h>
#include <isl/val_gmp.h>

#include <polylib/polylibgmp.h>

#include <trahrhe/count/count.h>
#include <trahrhe/count/internal.h>

/* workspace of PolyLib (rays of a polyhedron) */
#define TRAHRHE_POLYLIB_MAXRAYS 65536

static void polylib_error(const char *what) {
	fprintf(stderr, "Error: PolyLib counter: %s\n", what);
}

/* PolyLib's Value is a GMP integer (polylibgmp), only read here */
static __isl_give isl_val *val_from_value(isl_ctx *ctx, const Value v) {
	return isl_val_int_from_gmp(ctx, (mpz_ptr)v);
}

/**
 * @brief The constraints of `b` (no divs; n vars then m params) as a PolyLib
 * constraint matrix: [eq = 0 / ineq = 1, vars, params, constant].
 */
static Matrix *bset_to_matrix(__isl_keep isl_basic_set *b, int n, int m) {
	isl_constraint_list *list = isl_basic_set_get_constraint_list(b);
	isl_size nc = isl_constraint_list_n_constraint(list);
	if (nc < 0) {
		isl_constraint_list_free(list);
		return NULL;
	}
	Matrix *mat = Matrix_Alloc((unsigned)nc, (unsigned)(n + m + 2));
	for (int r = 0; r < nc && mat != NULL; r++) {
		isl_constraint *c = isl_constraint_list_get_at(list, r);
		value_set_si(mat->p[r][0], isl_constraint_is_equality(c) ? 0 : 1);
		for (int i = 0; i < n; i++) {
			isl_val *v = isl_constraint_get_coefficient_val(c, isl_dim_set, i);
			isl_val_get_num_gmp(v, mat->p[r][1 + i]);
			isl_val_free(v);
		}
		for (int j = 0; j < m; j++) {
			isl_val *v =
				isl_constraint_get_coefficient_val(c, isl_dim_param, j);
			isl_val_get_num_gmp(v, mat->p[r][1 + n + j]);
			isl_val_free(v);
		}
		isl_val *v = isl_constraint_get_constant_val(c);
		isl_val_get_num_gmp(v, mat->p[r][1 + n + m]);
		isl_val_free(v);
		isl_constraint_free(c);
	}
	isl_constraint_list_free(list);
	return mat;
}

/* a PolyLib domain (union of polyhedra on the m params) as an isl set */
static __isl_give isl_set *domain_to_set(Polyhedron *dom,
										 __isl_keep isl_space *params, int m) {
	isl_ctx *ctx = isl_space_get_ctx(params);
	isl_set *res = isl_set_empty(isl_space_copy(params));
	for (Polyhedron *p = dom; p != NULL && res != NULL; p = p->next) {
		POL_ENSURE_INEQUALITIES(p);
		if ((int)p->Dimension != m) {
			polylib_error("unexpected dimension of a validity domain");
			return isl_set_free(res);
		}
		isl_local_space *ls =
			isl_local_space_from_space(isl_space_copy(params));
		isl_basic_set *b = isl_basic_set_universe(isl_space_copy(params));
		for (unsigned r = 0; r < p->NbConstraints; r++) {
			Value *row = p->Constraint[r];
			isl_constraint *c =
				value_zero_p(row[0])
					? isl_constraint_alloc_equality(isl_local_space_copy(ls))
					: isl_constraint_alloc_inequality(isl_local_space_copy(ls));
			for (int j = 0; j < m; j++) {
				c = isl_constraint_set_coefficient_val(
					c, isl_dim_param, j, val_from_value(ctx, row[1 + j]));
			}
			c = isl_constraint_set_constant_val(
				c, val_from_value(ctx, row[1 + m]));
			b = isl_basic_set_add_constraint(b, c);
		}
		isl_local_space_free(ls);
		res = isl_set_union(res, isl_set_from_basic_set(b));
	}
	return isl_set_coalesce(res);
}

/* an evalue of PolyLib as an isl quasi-polynomial on the params */
static __isl_give isl_qpolynomial *evalue_to_qp(const evalue *e,
												__isl_keep isl_space *params) {
	isl_ctx *ctx = isl_space_get_ctx(params);
	if (value_notzero_p(e->d)) {
		isl_val *v =
			isl_val_div(val_from_value(ctx, e->x.n), val_from_value(ctx, e->d));
		return isl_qpolynomial_val_on_domain(isl_space_copy(params), v);
	}
	const enode *p = e->x.p;
	if (p == NULL || p->size < 1) {
		polylib_error("empty node in an Ehrhart polynomial");
		return NULL;
	}
	int pos = p->pos - 1;
	if (p->type == polynomial) {
		/* Horner: sum_i arr[i] p^i (a constant node may have no param) */
		isl_qpolynomial *res = evalue_to_qp(&p->arr[p->size - 1], params);
		if (p->size == 1) {
			return res;
		}
		isl_qpolynomial *var = isl_qpolynomial_var_on_domain(
			isl_space_copy(params), isl_dim_param, pos);
		for (int i = p->size - 2; i >= 0 && res != NULL; i--) {
			res = isl_qpolynomial_add(
				isl_qpolynomial_mul(res, isl_qpolynomial_copy(var)),
				evalue_to_qp(&p->arr[i], params));
		}
		isl_qpolynomial_free(var);
		return res;
	}
	if (p->type == periodic) {
		/* arr[p mod size] */
		isl_qpolynomial *res =
			isl_qpolynomial_zero_on_domain(isl_space_copy(params));
		for (int r = 0; r < p->size && res != NULL; r++) {
			isl_aff *aff = isl_aff_var_on_domain(
				isl_local_space_from_space(isl_space_copy(params)),
				isl_dim_param, pos);
			isl_qpolynomial *t = isl_qpolynomial_mul(
				trahrhe_qp_residue_indicator(params, aff, p->size, r),
				evalue_to_qp(&p->arr[r], params));
			res = isl_qpolynomial_add(res, t);
		}
		return res;
	}
	polylib_error("unsupported node (evector) in an Ehrhart polynomial");
	return NULL;
}

/* PolyLib's "degenerate domain" result: the constant -1 */
static bool evalue_is_failure(const evalue *e) {
	return value_notzero_p(e->d) && value_one_p(e->d) && value_mone_p(e->x.n);
}

static __isl_give isl_pw_qpolynomial *pw_zero(__isl_keep isl_space *params) {
	return isl_pw_qpolynomial_alloc(
		isl_set_empty(isl_space_copy(params)),
		isl_qpolynomial_zero_on_domain(isl_space_copy(params)));
}

static __isl_give isl_pw_qpolynomial *card_bset(__isl_keep isl_basic_set *bset,
												__isl_keep isl_space *params) {
	isl_size m = isl_space_dim(params, isl_dim_param);
	isl_size n0 = isl_basic_set_dim(bset, isl_dim_set);
	if (m < 0 || n0 < 0) {
		return NULL;
	}
	if (n0 == 0) {
		isl_set *dom =
			isl_set_params(isl_set_from_basic_set(isl_basic_set_copy(bset)));
		return isl_pw_qpolynomial_alloc(
			dom, isl_qpolynomial_one_on_domain(isl_space_copy(params)));
	}

	/* the divs as plain vars: the count does not change */
	isl_basic_set *lifted =
		isl_basic_set_flatten(isl_basic_set_lift(isl_basic_set_copy(bset)));
	isl_size n = isl_basic_set_dim(lifted, isl_dim_set);
	Matrix *mat = n < 0 ? NULL : bset_to_matrix(lifted, n, m);
	isl_basic_set_free(lifted);
	if (mat == NULL) {
		return NULL;
	}
	Polyhedron *poly = Constraints2Polyhedron(mat, TRAHRHE_POLYLIB_MAXRAYS);
	Matrix_Free(mat);
	Polyhedron *ctx_poly = Universe_Polyhedron((unsigned)m);
	if (poly == NULL || ctx_poly == NULL) {
		Domain_Free(poly);
		Domain_Free(ctx_poly);
		polylib_error("failed to build the polyhedron");
		return NULL;
	}
	if (emptyQ(poly)) {
		Domain_Free(poly);
		Domain_Free(ctx_poly);
		return pw_zero(params);
	}

	Enumeration *en =
		Polyhedron_Enumerate(poly, ctx_poly, TRAHRHE_POLYLIB_MAXRAYS, NULL);
	Domain_Free(poly);
	Domain_Free(ctx_poly);

	/* the validity domains may share their boundaries: keep the first */
	isl_pw_qpolynomial *res = pw_zero(params);
	isl_set *done = isl_set_empty(isl_space_copy(params));
	for (Enumeration *e = en; e != NULL && res != NULL; e = e->next) {
		if (evalue_is_failure(&e->EP)) {
			polylib_error("degenerate domain");
			res = isl_pw_qpolynomial_free(res);
			break;
		}
		isl_set *dom = domain_to_set(e->ValidityDomain, params, m);
		isl_qpolynomial *qp = evalue_to_qp(&e->EP, params);
		if (dom == NULL || qp == NULL) {
			isl_set_free(dom);
			isl_qpolynomial_free(qp);
			res = isl_pw_qpolynomial_free(res);
			break;
		}
		isl_set *piece =
			isl_set_subtract(isl_set_copy(dom), isl_set_copy(done));
		done = isl_set_coalesce(isl_set_union(done, dom));
		res = isl_pw_qpolynomial_add(res, isl_pw_qpolynomial_alloc(piece, qp));
	}
	isl_set_free(done);
	Enumeration_Free(en);
	return res;
}

__isl_give isl_pw_qpolynomial *
trahrhe_set_card_polylib(__isl_take isl_set *set) {
	if (set == NULL) {
		return NULL;
	}
	isl_space *params = isl_space_params(isl_set_get_space(set));
	set = isl_set_make_disjoint(set);
	isl_basic_set_list *list = isl_set_get_basic_set_list(set);
	isl_set_free(set);
	isl_size n = isl_basic_set_list_n_basic_set(list);
	isl_pw_qpolynomial *res = n < 0 ? NULL : pw_zero(params);
	for (int i = 0; i < n && res != NULL; i++) {
		isl_basic_set *b = isl_basic_set_list_get_at(list, i);
		isl_pw_qpolynomial *pw = card_bset(b, params);
		isl_basic_set_free(b);
		res = pw == NULL ? isl_pw_qpolynomial_free(res)
						 : isl_pw_qpolynomial_add(res, pw);
	}
	isl_basic_set_list_free(list);
	isl_space_free(params);
	return isl_pw_qpolynomial_coalesce(res);
}
