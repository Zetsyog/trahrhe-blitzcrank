/**
 * @file
 * [_PB_TSTEPS, _PB_N] -> { [t0, t1, t2, t3] : 0 < t0 <= _PB_TSTEPS
 *     and 2 + 2t0 <= t1 < _PB_N + 2t0 and 2 + 2t0 <= t2 < _PB_N + 2t0
 *     and 2 + 2t0 <= t3 < _PB_N + 2t0 }
 */
#define NDIM 4
#define NPARAM 2
#define D0 t0
#define D1 t1
#define D2 t2
#define D3 t3
#include "rank_check.h"

/**
 * @brief Not in the list: {4, 3}, and any N = 3 with T >= 2 (known bug,
 * TODO.md 2.). With N = 3 each t0 has the single t1 = 2 + 2t0, so the slice t0
 * in [1, 2] has t1 in {4, 6}. The dichotomy of t1_trahrhe_t1 probes t1 = 5,
 * which has no point: t1_Ranking(5, 2, 6, 6, ...) prints "no corresponding
 * domain" and exits.
 */
static const long PARAM_SETS[][RC_NPARAM_ALLOC] = {{1, 3}, {2, 4}, {3, 5}};

static void enumerate(const long *p, rc_points *out) {
	const long T = p[0], N = p[1];
	for (long t0 = 1; t0 <= T; t0++)
		for (long t1 = 2 + 2 * t0; t1 < N + 2 * t0; t1++)
			for (long t2 = 2 + 2 * t0; t2 < N + 2 * t0; t2++)
				for (long t3 = 2 + 2 * t0; t3 < N + 2 * t0; t3++)
					VISIT(out, t0, t1, t2, t3);
}

/** @brief large parameters (roundtrip-*, without enumeration) */
static const long LARGE_PARAM_SETS[][RC_NPARAM_ALLOC] = {{10, 100}, {200, 1000}};

static int in_domain(const long *x, const long *p) {
	const long T = p[0], N = p[1], t0 = x[0];
	if (!(0 < t0 && t0 <= T)) {
		return 0;
	}
	for (int d = 1; d < 4; d++) {
		if (!(2 + 2 * t0 <= x[d] && x[d] < N + 2 * t0)) {
			return 0;
		}
	}
	return 1;
}

RC_MAIN()
