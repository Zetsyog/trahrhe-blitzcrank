/* [_PB_TSTEPS, _PB_N] -> { [t0, t1, t2, t3] : 0 < t0 <= _PB_TSTEPS
 *     and 2 + 2t0 <= t1 < _PB_N + 2t0 and 2 + 2t0 <= t2 < _PB_N + 2t0
 *     and 2 + 2t0 <= t3 < _PB_N + 2t0 } */
#define NDIM 4
#define NPARAM 2
#define D0 t0
#define D1 t1
#define D2 t2
#define D3 t3
#include "rank_check.h"

static const long PARAM_SETS[][RC_NPARAM_ALLOC] = {{1, 3}, {2, 4}, {3, 5}};

static void enumerate(const long *p, rc_points *out) {
	const long T = p[0], N = p[1];
	for (long t0 = 1; t0 <= T; t0++)
		for (long t1 = 2 + 2 * t0; t1 < N + 2 * t0; t1++)
			for (long t2 = 2 + 2 * t0; t2 < N + 2 * t0; t2++)
				for (long t3 = 2 + 2 * t0; t3 < N + 2 * t0; t3++)
					VISIT(out, t0, t1, t2, t3);
}

RC_MAIN()
