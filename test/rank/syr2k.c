/**
 * @file
 * [_PB_N, _PB_M] -> { [t1, t2] : _PB_M > 0 and t1 < _PB_N and 0 <= t2 <= t1 }
 */
#define NDIM 2
#define NPARAM 2
#define D0 t1
#define D1 t2
#include "rank_check.h"

static const long PARAM_SETS[][RC_NPARAM_ALLOC] = {{1, 1}, {4, 1}, {9, 3}, {2, 1}, {1, 9}};

static void enumerate(const long *p, rc_points *out) {
	const long _PB_N = p[0];
	for (long t1 = 0; t1 < _PB_N; t1++)
		for (long t2 = 0; t2 <= t1; t2++)
			VISIT(out, t1, t2);
}

/** @brief large parameters (roundtrip-*, without enumeration) */
static const long LARGE_PARAM_SETS[][RC_NPARAM_ALLOC] = {
	{100000, 1}, {10000000, 5}};

static int in_domain(const long *x, const long *p) {
	const long _PB_N = p[0], t1 = x[0], t2 = x[1];
	return t1 < _PB_N && 0 <= t2 && t2 <= t1;
}

RC_MAIN()
