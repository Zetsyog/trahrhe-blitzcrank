/* [N, M] -> { [i, j, k] : N >= 11 and M >= 101 and 0 <= i < N
 *                         and i <= j < M and j < k < N } */
#define NDIM 3
#define NPARAM 2
#define D0 i
#define D1 j
#define D2 k
#include "rank_check.h"

static const long PARAM_SETS[][RC_NPARAM_ALLOC] = {
	{11, 101}, {12, 101}, {14, 150}};

static void enumerate(const long *p, rc_points *out) {
	const long N = p[0], M = p[1];
	for (long i = 0; i < N; i++)
		for (long j = i; j < M; j++)
			for (long k = j + 1; k < N; k++)
				VISIT(out, i, j, k);
}

RC_MAIN()
