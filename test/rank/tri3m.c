/* [N, M] -> { [i, j, k] : 0 <= i < N and 0 <= j <= i and 0 <= k <= M } */
#define NDIM 3
#define NPARAM 2
#define D0 i
#define D1 j
#define D2 k
#include "rank_check.h"

static const long PARAM_SETS[][RC_NPARAM_ALLOC] = {{1, 0}, {3, 2}, {6, 4}};

static void enumerate(const long *p, rc_points *out) {
	const long N = p[0], M = p[1];
	for (long i = 0; i < N; i++)
		for (long j = 0; j <= i; j++)
			for (long k = 0; k <= M; k++)
				VISIT(out, i, j, k);
}

RC_MAIN()
