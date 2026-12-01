/* [_PB_N, _PB_M] -> { [t1, t2] : _PB_M > 0 and t1 < _PB_N and 0 <= t2 <= t1 } */
#define NDIM 2
#define NPARAM 2
#define D0 t1
#define D1 t2
#include "rank_check.h"

static const long PARAM_SETS[][RC_NPARAM_ALLOC] = {{1, 1}, {4, 1}, {9, 3}};

static void enumerate(const long *p, rc_points *out) {
	const long _PB_N = p[0];
	for (long t1 = 0; t1 < _PB_N; t1++)
		for (long t2 = 0; t2 <= t1; t2++)
			VISIT(out, t1, t2);
}

RC_MAIN()
