/* [N, M] -> { [i, j] : 0 <= i < N and 0 <= j < M } */
#define NDIM 2
#define NPARAM 2
#define D0 i
#define D1 j
#include "rank_check.h"

static const long PARAM_SETS[][RC_NPARAM_ALLOC] = {
	{1, 1}, {3, 5}, {6, 2}, {7, 7}};

static void enumerate(const long *p, rc_points *out) {
	const long N = p[0], M = p[1];
	for (long i = 0; i < N; i++)
		for (long j = 0; j < M; j++)
			VISIT(out, i, j);
}

RC_MAIN()
