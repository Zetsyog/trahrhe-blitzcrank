/**
 * @file
 * Quasi-polynomial helpers of the counters (see internal.h)
 */
#include <isl/val.h>

#include <trahrhe/count/internal.h>

__isl_give isl_qpolynomial *
trahrhe_qp_residue_indicator(__isl_keep isl_space *params,
							 __isl_take isl_aff *aff, long mod, long r) {
	isl_ctx *ctx = isl_space_get_ctx(params);
	isl_qpolynomial *res =
		isl_qpolynomial_one_on_domain(isl_space_copy(params));
	if (mod <= 1) {
		isl_aff_free(aff);
		return res;
	}
	aff = isl_aff_mod_val(aff, isl_val_int_from_si(ctx, mod));
	isl_qpolynomial *m = isl_qpolynomial_from_aff(aff);
	for (long s = 0; s < mod; s++) {
		if (s == r) {
			continue;
		}
		isl_qpolynomial *fac = isl_qpolynomial_add(
			isl_qpolynomial_copy(m),
			isl_qpolynomial_val_on_domain(isl_space_copy(params),
										  isl_val_int_from_si(ctx, -s)));
		fac = isl_qpolynomial_scale_val(
			fac,
			isl_val_div(isl_val_one(ctx), isl_val_int_from_si(ctx, r - s)));
		res = isl_qpolynomial_mul(res, fac);
	}
	isl_qpolynomial_free(m);
	return res;
}
