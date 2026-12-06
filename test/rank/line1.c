/**
 * @file
 * [N] -> { [i] : 3 <= i <= N + 2 }
 * One dimension, with an offset lower bound so that the rank is not i + 1
 */
#define NDIM 1
#define NPARAM 1
#define D0 i
#include "rank_check.h"

static const long PARAM_SETS[][RC_NPARAM_ALLOC] = {{1}, {2}, {5}, {17}};

static void enumerate(const long *p, rc_points *out) {
	const long N = p[0];
	for (long i = 3; i <= N + 2; i++)
		VISIT(out, i);
}

/** @brief large parameters (roundtrip-*, without enumeration) */
static const long LARGE_PARAM_SETS[][RC_NPARAM_ALLOC] = {
	{1000000}, {1000000000000}};

static int in_domain(const long *x, const long *p) {
	return 3 <= x[0] && x[0] <= p[0] + 2;
}

RC_MAIN()
